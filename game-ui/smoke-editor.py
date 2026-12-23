"""Serve the real editor and Results against a temporary, local-only library for smoke-editor.mjs."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import shutil
import tempfile
from pathlib import Path

import serve
from attached import AttachedWorkflow

from rfproteina.disease import ui
from rfproteina.disease.structure_view import StructureTrio
from rfproteina.disease.ui import BrowserSession


def run(port: int, *, gallery: bool = False) -> None:
    with tempfile.TemporaryDirectory(prefix="editor-test-") as folder, serve.GameServer(port) as server:
        root = Path(folder)
        for name in ("configs/inference.yaml", "website/assets/structures/cam_resolved.cif.gz"):
            destination = root / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(serve.REPOSITORY / name, destination)
        serve.REPOSITORY = root
        ui.STRUCTURE_REPOSITORY = root
        source = root / "example.cif"
        original = gzip.decompress(destination.read_bytes())
        source.write_bytes(original)

        class FixtureHandler(serve.Handler):
            def do_GET(self) -> None:
                if self.path == "/editor-test-fixture":
                    self._json({
                        "temporary": True,
                        "gallery": gallery,
                        "source": hashlib.sha256(source.read_bytes()).hexdigest(),
                        "results": session._server.server_address[1],
                    })
                    return
                super().do_GET()

        server.RequestHandlerClass = FixtureHandler
        session = BrowserSession(embedded=True)
        session.note_structures([StructureTrio("Example", "Two chains", source, ("A",), source, ("A",), ("B",))])
        page = session.done_page()
        if gallery:
            # A saved report reuses the actual three canvases above the report.
            # This example contains only a heading and a read-only note.
            header = '<section class="atom-views">'
            board = """<section class="screen-board-page"><h2>Example</h2>
<article class="axis-board"><h3>Two chains</h3>
<div class="axis-panels"><p>Example report</p></div>
</article></section>"""
            assert page.count(header) == 1
            page = page.replace(header, board + header)
        session.remember(page)
        session._ensure()
        try:
            server.workflow = AttachedWorkflow(session._server.server_address, lambda: None)
            print(server.origin, flush=True)
            server.serve_forever()
        except KeyboardInterrupt:
            pass
        finally:
            session.close()
            assert source.read_bytes() == original


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=4194)
    parser.add_argument("--gallery", action="store_true")
    args = parser.parse_args()
    run(args.port, gallery=args.gallery)
