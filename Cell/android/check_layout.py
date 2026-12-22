"""Check layout or concurrent Mirror use against the resources in a built Android APK."""

import argparse
import json
import subprocess
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Thread
from zipfile import ZipFile

from build_assets import UI, bundled_page, literal, verify

HERE = Path(__file__).resolve().parent


def check_layout(apk: Path, browser: Path, *, pair: bool = False) -> None:
    verify(apk)
    with ZipFile(apk) as package:
        routes = json.loads(package.read("assets/routes.json"))
        pages = {url: (mime, package.read("assets/" + name)) for url, (name, mime) in routes.items()}
    if b'id="phone-connection"' not in pages["/"][1] or b"shared-navigation" in pages["/"][1]:
        raise ValueError("Expected the independent Android workspace")

    # The browser harness supplies sample records. Never proxy to the user's desktop.
    pages["/api/ai/presets"] = ("application/json", b'{"presets":[]}')
    if pair:
        desktop = bundled_page(literal(UI / "serve.py", "BUNDLES"))
        pages["/desktop-fixture"] = ("text/html", desktop.encode())

    class Resources(BaseHTTPRequestHandler):
        def do_GET(self) -> None:
            item = pages.get(self.path.partition("?")[0])
            if item is None:
                self.send_error(404)
                return
            mime, body = item
            self.send_response(200)
            self.send_header("Content-Type", mime + ("; charset=utf-8" if mime.startswith("text/") else ""))
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, _format: str, *_args) -> None:
            pass

    with ThreadingHTTPServer(("127.0.0.1", 0), Resources) as server:
        worker = Thread(target=server.serve_forever, daemon=True)
        worker.start()
        try:
            script = "Cell/android/check_pair.mjs" if pair else "game-ui/smoke.mjs"
            flags = [] if pair else ["--layout", "--isolated=17a7936a"]
            subprocess.run(["node", script, browser, str(server.server_port), *flags], check=True, cwd=HERE.parents[1])
        finally:
            server.shutdown()
            worker.join()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("browser", type=Path, help="Chrome or Edge executable")
    parser.add_argument("--apk", type=Path, default=HERE / "HUMAN.apk")
    parser.add_argument("--pair", action="store_true", help="Test concurrent use with Mirror and a simulated local job")
    args = parser.parse_args()
    check_layout(args.apk, args.browser.resolve(strict=True), pair=args.pair)
