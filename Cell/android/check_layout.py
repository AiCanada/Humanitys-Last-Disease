"""Test Android's bundled UI in a disposable browser without starting the phone runtime."""

import argparse
import json
import re
import subprocess
import tempfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Thread
from zipfile import ZipFile

from build_assets import UI, build, bundled_page, literal, verify

HERE = Path(__file__).resolve().parent


def source_pages() -> dict[str, tuple[str, bytes]]:
    with tempfile.TemporaryDirectory(prefix="human-ui-assets-") as tmp:
        assets = Path(tmp)
        build(assets)
        routes = json.loads((assets / "routes.json").read_bytes())
        return {url: (mime, (assets / name).read_bytes()) for url, (name, mime) in routes.items()}


def workspace_policy() -> str:
    # Reproduce WebView's restrictions. A browser without this header used to
    # pass the surface tests while the installed app refused the worker.
    java = HERE / "src/org/aicanada/human/cell/PhoneWorkspace.java"
    source = java.read_text(encoding="utf-8")
    match = re.search(r'headers\.put\("Content-Security-Policy",\s*((?:"[^"]*"\s*\+\s*)*"[^"]*")\);', source)
    if not match:
        raise ValueError("Could not read the Android workspace policy")
    return "".join(re.findall(r'"([^"]*)"', match[1]))


def check_layout(apk: Path | None, browser: Path, *, pair: bool = False, standalone: bool = False) -> None:
    if apk is None:
        pages = source_pages()
        if standalone:
            downloads = (HERE / "assets/downloads.js").read_bytes()
            recorder = (UI / "mp4.js").read_bytes() + b"\n;" + (HERE / "assets/encoder.js").read_bytes()
    else:
        verify(apk)
        with ZipFile(apk) as package:
            routes = json.loads(package.read("assets/routes.json"))
            pages = {url: (mime, package.read("assets/" + name)) for url, (name, mime) in routes.items()}
            if standalone:
                downloads = package.read("assets/downloads.js")
                recorder = (
                    package.read("assets/mp4.js") + b"\n;" + package.read("assets/encoder.js")
                    if b'id="scene-edit-structure"' in pages["/"][1]
                    else None
                )
    if b'id="phone-connection"' not in pages["/"][1] or b"shared-navigation" in pages["/"][1]:
        raise ValueError("Expected the independent Android workspace")

    # The browser harness supplies sample records. Never proxy to the user's desktop.
    pages["/api/ai/presets"] = ("application/json", b'{"presets":[]}')
    policy = workspace_policy() if standalone else None
    legacy = standalone and apk is not None and b'id="scene-edit-structure"' not in pages["/"][1]
    if standalone:
        # Inject the same download script as CellDownloads.installBlobSupport.
        # It lives outside the HTTP routes in the actual application.
        pages["/android-test/downloads.js"] = ("application/javascript", downloads)
        if recorder is not None:
            pages["/android-test/recorder.js"] = ("application/javascript", recorder)
    if pair:
        # Mirror always loads today's desktop. A previously installed phone
        # can have different stylesheets, bundles and translations.
        desktop = pages.copy() if apk is None else source_pages()
        desktop["/"] = ("text/html", bundled_page(literal(UI / "serve.py", "BUNDLES")).encode())
        desktop["/api/ai/presets"] = pages["/api/ai/presets"]
        pages.update({"/desktop-fixture" + url: item for url, item in desktop.items()})

    class Resources(BaseHTTPRequestHandler):
        def do_GET(self) -> None:
            item = pages.get(self.path.partition("?")[0])
            if item is None:
                self.send_error(404)
                return
            mime, body = item
            self.send_response(200)
            self.send_header("Content-Type", mime + ("; charset=utf-8" if mime.startswith("text/") else ""))
            if policy:
                self.send_header("Content-Security-Policy", policy)
                self.send_header("X-Content-Type-Options", "nosniff")
                self.send_header("Cache-Control", "no-store")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, _format: str, *_args) -> None:
            pass

    class FixtureServer(ThreadingHTTPServer):
        # Each of the two isolated browsers requests a complete set of
        # assets on first paint. Keep both bursts in the loopback queue.
        request_queue_size = max(32, 2 * len(pages))

    with FixtureServer(("127.0.0.1", 0), Resources) as server:
        worker = Thread(target=server.serve_forever, daemon=True)
        worker.start()
        try:
            if pair or standalone:
                script = "Cell/android/check_pair.mjs" if pair else "Cell/android/check_standalone.mjs"
                flags = ["--legacy-viewer"] if legacy else []
                if standalone and apk is None:
                    flags.append("--current")
            else:
                script = "game-ui/smoke.mjs"
                flags = ["--layout", "--isolated=17a7936a"]
            subprocess.run(["node", script, browser, str(server.server_port), *flags], check=True, cwd=HERE.parents[1])
        finally:
            server.shutdown()
            worker.join()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("browser", type=Path, help="Chrome or Edge executable")
    bundle = parser.add_mutually_exclusive_group()
    bundle.add_argument("--apk", type=Path, default=HERE / "HUMAN.apk")
    bundle.add_argument("--source", action="store_true", help="Package the current interface in a temporary directory")
    suite = parser.add_mutually_exclusive_group()
    suite.add_argument("--pair", action="store_true", help="Test concurrent use with Mirror and a simulated local job")
    suite.add_argument(
        "--standalone", action="store_true", help="Test touch, folding and graphics under the WebView policy",
    )
    args = parser.parse_args()
    check_layout(
        None if args.source else args.apk, args.browser.resolve(strict=True),
        pair=args.pair, standalone=args.standalone,
    )
