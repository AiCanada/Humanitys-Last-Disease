"""The game UI opens the disease panel and ignores every other line it prints."""

from __future__ import annotations

import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from workflow import (
    PANEL_URL,
    DiseaseWorkflow,
    WorkflowError,
    live_target,
    panel_request,
    rewrite_location,
    rewrite_panel_html,
)


class WorkflowTest(unittest.TestCase):
    def test_only_the_loopback_panel_address_is_accepted(self) -> None:
        self.assertEqual(PANEL_URL.fullmatch("Option panel: http://127.0.0.1:4174/").group(1), "http://127.0.0.1:4174/")
        for line in (
            "Option panel: http://127.0.0.1:4174/step/0",
            "Option panel: http://example.com/",
            "Run log: /home/fixture-user/run.log",
            "Option panel: http://127.0.0.1:9/Users/example",
        ):
            self.assertIsNone(PANEL_URL.fullmatch(line))

    def test_open_uses_the_panel_address_and_stop_ends_it(self) -> None:
        with tempfile.TemporaryDirectory() as raw:
            root = Path(raw)
            script = root / "panel.py"
            script.write_text(
                "import time\n"
                "print('Run log: /home/fixture-user/run.log', flush=True)\n"
                "print('Option panel: http://127.0.0.1:9/', flush=True)\n"
                "time.sleep(30)\n",
                encoding="utf-8",
            )
            workflow = DiseaseWorkflow([sys.executable, "-B", str(script)], cwd=root)
            self.addCleanup(workflow.stop)
            opened = workflow.open(timeout=10)
            self.assertEqual(opened, {"running": True, "ready": True, "url": "/workflow/live/"})
            self.assertEqual(workflow.upstream(), ("127.0.0.1", 9))
            self.assertNotIn("fixture-user", str(opened))
            self.assertNotIn("127.0.0.1:9", str(opened))
            self.assertEqual(workflow.stop(), {"running": False, "ready": False, "url": ""})
            self.assertIsNone(workflow.upstream())

    def test_stop_and_reopen_while_another_process_inherits_panel_output(self) -> None:
        with tempfile.TemporaryDirectory() as raw, ThreadPoolExecutor(max_workers=1) as pool:
            root = Path(raw)
            script = root / "panel.py"
            script.write_text(
                "import subprocess, sys, time\n"
                "from pathlib import Path\n"
                "if 'writer' in sys.argv:\n"
                "    deadline = time.monotonic() + 15\n"
                "    while not Path('release').exists() and time.monotonic() < deadline:\n"
                "        time.sleep(0.02)\n"
                "else:\n"
                "    if not Path('started').exists():\n"
                "        Path('started').touch()\n"
                "        subprocess.Popen([sys.executable, '-B', __file__, 'writer'])\n"
                "    print('Option panel: http://127.0.0.1:4174/', flush=True)\n"
                "    time.sleep(20)\n",
                encoding="utf-8",
            )
            workflow = DiseaseWorkflow([sys.executable, "-B", str(script)], cwd=root)
            try:
                workflow.open(timeout=5)
                first = workflow.status()["session"]
                # The launcher holds its shared workflow lock until stop returns.
                stopped = pool.submit(workflow.stop).result(timeout=2)
                self.assertFalse(stopped["running"])
                self.assertTrue(workflow.open(timeout=5)["ready"])
                self.assertNotEqual(workflow.status()["session"], first)
            finally:
                (root / "release").touch()
                workflow.stop()

    def test_link_rewrite_preserves_non_panel_urls_and_quote_boundaries(self) -> None:
        session = "a" * 32
        prefix = "/workflow/live/" + session
        for quote in ("'", '"'):
            other = "'" if quote == '"' else '"'
            with self.subTest(quote=quote):
                unchanged = (
                    f"href={quote}//example.org/file{quote} href={quote}/workflow/live?query{quote} "
                    f"ésrc={quote}/asset{quote} href=\n{quote}/unrelated{quote} "
                    f"{quote}/closed{other} {quote}/progressive{quote} {quote}/step{quote}"
                )
                links = f"href={quote}/file{quote} src={quote}/image{quote} replace({quote}/{quote})"
                expected = links.replace(quote + "/", quote + prefix + "/")
                body = (unchanged + " " + links).encode()
                result = rewrite_panel_html(body, session=session)
                self.assertEqual(result, (unchanged + " " + expected).encode())
                self.assertEqual(rewrite_panel_html(result, session=session), result)
        invalid = b'\xff href="/file"'
        self.assertEqual(rewrite_panel_html(invalid), invalid)

    def test_the_page_path_stays_on_this_server(self) -> None:
        self.assertEqual(live_target("/workflow/live/"), "/")
        self.assertEqual(live_target("/workflow/live"), "/")
        self.assertEqual(live_target("/workflow/live/step/0?open=1"), "/step/0?open=1")
        self.assertEqual(live_target("/workflow/live/a..b?q=//../"), "/a..b?q=//../")
        for suffix in ("ly/step/1", "//other", "/step//", "/step/../next", "/step/..", "/.."):
            self.assertIsNone(live_target("/workflow/live" + suffix))
        self.assertIsNone(live_target("/workflow/live/../secret"))
        self.assertIsNone(live_target("/api/workflow"))
        sample = (
            '<form method="post" action="/"></form>'
            '<a href="/structure/report/abc"></a>'
            '<script src="/viewer/3dmol.js"></script>'
            '<script>window.location.replace("/closed");'
            'window.location.replace("/step/" + next);'
            'window.location.replace("/");'
            'var endpoint = "/structure/hotspot-evidence/" + token;'
            'readPollJSON("/progress", poll.controller);'
            'const libraryUrl = "/viewer/3dmol.js";</script>'
        )
        rewritten = rewrite_panel_html(sample.encode()).decode()
        self.assertIn('action="/workflow/live/"', rewritten)
        self.assertIn('href="/workflow/live/structure/report/abc"', rewritten)
        self.assertIn('src="/workflow/live/viewer/3dmol.js"', rewritten)
        self.assertIn('replace("/workflow/live/closed")', rewritten)
        self.assertIn('replace("/workflow/live/step/" + next)', rewritten)
        self.assertIn('replace("/workflow/live/")', rewritten)
        self.assertIn('"/workflow/live/structure/hotspot-evidence/"', rewritten)
        self.assertIn('"/workflow/live/progress"', rewritten)
        self.assertIn('"/workflow/live/viewer/3dmol.js"', rewritten)
        self.assertNotIn('action="/"', rewritten.replace('action="/workflow/live/"', ""))
        self.assertEqual(rewrite_location("/step/0"), "/workflow/live/step/0")
        self.assertEqual(rewrite_location("/workflow/live/step/0"), "/workflow/live/step/0")
        self.assertEqual(
            rewrite_location("http://127.0.0.1:9/step/1", ("127.0.0.1", 9)),
            "/workflow/live/step/1",
        )
        self.assertEqual(rewrite_location("https://example.com/step/0"), "https://example.com/step/0")
        self.assertEqual(rewrite_panel_html(b"\xff"), b"\xff")

    def test_navigation_polling_forms_and_resources_follow_their_original_session(self) -> None:
        session = "a" * 32
        prefix = "/workflow/live/" + session
        self.assertEqual(panel_request("/?open=1&session=" + session), (session, "/?open=1"))
        self.assertEqual(panel_request("/" + session + "/step/4"), (session, "/step/4"))
        self.assertEqual(panel_request("/" + session + "/path?x=1"), (session, "/path?x=1"))
        self.assertEqual(panel_request("/step/4"), ("", "/step/4"))
        self.assertEqual(panel_request("/?session=" + session + "&session=" + session)[0], "")
        self.assertEqual(panel_request("/?session=bad")[0], "")
        self.assertEqual(rewrite_location("/step/0", session=session), prefix + "/step/0")
        self.assertEqual(rewrite_location(prefix + "/step/0", session=session), prefix + "/step/0")
        self.assertEqual(
            rewrite_location("http://127.0.0.1:9/step/1", ("127.0.0.1", 9), session=session),
            prefix + "/step/1",
        )
        markup = (
            b'<form action="/"><a href="/structure/report/entry">Report</a></form>'
            b'<script src="/viewer/library.js"></script><script>'
            b'window.location.replace("/step/" + next);readPollJSON("/progress", poll);'
            b'fetch("/structure/view/" + token);window.location.replace("/closed");</script>'
        )
        bound = rewrite_panel_html(markup, session=session)
        for path in ("/", "/structure/report/entry", "/viewer/library.js", "/step/", "/progress",
                     "/structure/view/", "/closed"):
            self.assertIn(f'"{prefix}{path}"'.encode(), bound)
        self.assertEqual(rewrite_panel_html(bound, session=session), bound)

    def test_timed_out_opener_cannot_close_a_replacement_session(self) -> None:
        workflow = DiseaseWorkflow()
        old = workflow._ready
        replacement = type(old)()
        workflow._ready = replacement
        workflow.stop(opening=old)
        self.assertFalse(replacement.is_set())

    def test_a_panel_that_exits_without_an_address_stays_closed(self) -> None:
        with tempfile.TemporaryDirectory() as raw:
            root = Path(raw)
            script = root / "panel.py"
            script.write_text(
                "print('Option panel: http://example.com/', flush=True)\nraise SystemExit(2)\n",
                encoding="utf-8",
            )
            workflow = DiseaseWorkflow([sys.executable, "-B", str(script)], cwd=root)
            self.addCleanup(workflow.stop)
            with self.assertRaises(WorkflowError) as caught:
                workflow.open(timeout=10)
            self.assertEqual(str(caught.exception), "The disease workflow did not open.")
            self.assertNotIn(str(root), str(caught.exception))


if __name__ == "__main__":
    unittest.main()
