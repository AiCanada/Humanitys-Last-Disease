"""Two inert form servers behind the real Game UI proxy, for smoke-workflows.mjs only.

No command, provider, job launcher, user's library or saved settings are used.
Only the test's allowlisted requests reach the application handler.
"""

from __future__ import annotations

import argparse
import csv
import os
import tempfile
from http import HTTPStatus
from pathlib import Path
from threading import Event, Lock, Thread
from time import sleep
from unittest.mock import patch
from urllib.parse import parse_qs

import serve
from attached import AttachedWorkflow

from rfproteina.disease import ui

SETUP = """
<div class="stack">
<section class="panel-disease" data-disease-only>
<label>Sample name <input type="text" name="disease" required></label>
<label>Reference <input type="text" name="catalog"></label>
<div class="uploads">
<div><label>Sample files <input type="file" name="target_structure" multiple></label></div>
<div><label>ID CSV <input type="file" name="structures_csv"></label></div>
</div>
<p><button type="button" data-open-longevity data-longevity-action="sample">Longevity</button></p>
</section>
<section class="panel-focus">
<label>Draft note <input type="text" name="draft"></label>
</section></div>"""
REVIEW = """
<section class="structure-rows">
<h2>Review</h2>
<label><input name="include" type="checkbox">Sample record</label>
<label>Review notes <textarea name="memo"></textarea></label>
</section>"""
SUMMARY = """
<section class="results-save">
<h2>Results</h2>
<label>Local notes <textarea name="notes"></textarea></label>
</section>"""

PAGES = [
    ("Setup", SETUP, "Continue"),
    ("Review", REVIEW, "Continue"),
    (
        "Generation",
        '<section class="panel-focus"><label>Notes <input type="text" name="notes"></label></section>',
        "Continue",
    ),
    ("Results", SUMMARY, "Close"),
]


def sample_page(step: int) -> str:
    title, body, label = PAGES[step]
    html = ui._page(title, body, label, local_assets=True)
    return html.replace('<form class="landing"', f'<form class="landing" data-step="{step}"', 1)


class SampleForms:
    """Use the real revisions, redirect, progress, uploads and close semantics with inert pages."""

    def __init__(self) -> None:
        self.link: AttachedWorkflow | None = None
        self.worker: Thread | None = None
        self.events: list[dict] = []
        self.release = Event()
        self.closing = Event()
        self.counts = Event()
        self.counts.set()

    def status(self) -> dict:
        if self.link is None:
            return {"running": False, "ready": False, "url": ""}
        return self.link.status()

    def upstream(self) -> tuple[str, int] | None:
        return self.link.upstream() if self.link else None

    def open(self) -> dict:
        if not self.status()["running"]:
            self.events.clear()
            self.closing.clear()
            self.release.clear()
            ready = Event()
            session = ui.BrowserSession(opener=lambda _: ready.set(), embedded=True)
            self.worker = Thread(target=self._serve, args=(session,), daemon=True)
            self.worker.start()
            if not ready.wait(10):
                raise RuntimeError("The sample panel did not open.")
            self.link = AttachedWorkflow(session._server.server_address, session.cancel_waiting_form)
        return self.status()

    def _serve(self, session: ui.BrowserSession) -> None:
        step = 0
        try:
            while not self.closing.is_set():
                data = session.exchange(sample_page(step), step)
                self.events.append({
                    "step": step, "files": len(data.get("target_structure", [])),
                    "CSV": len(data.get("structures_csv", [])), "shortcut": data.get("__action") == ["sample"],
                })
                if step == 2:
                    # A deterministic barrier allows exercising background progress and busy-close.
                    self.counts.wait(60)
                    session.note_progress(1, 4, "Sample", "Working")
                    self.release.wait(60)
                    self.release.clear()
                step = (step + 1) % len(PAGES)
        except ui.DesktopClosedError:
            pass
        finally:
            session.close()

    def stop(self) -> dict:
        if self.link:
            self.link.stop()
            self.worker.join(timeout=5)
            assert not self.worker.is_alive()
            self.link = None
        return self.status()

    def dispose(self) -> None:
        self.closing.set()
        self.counts.set()
        self.release.set()
        if self.worker and self.worker.is_alive():
            try:
                self.stop()
            except serve.WorkflowError:
                self.worker.join(timeout=5)


def examples() -> dict:
    return {
        "diseases": [], "structures": [], "revision": "fixture",
        "runs": [
            {"id": key, "name": name, "disease": "Sample", "target": "Demo", "savedAt": "2026-01-01"}
            for key, name in (("sample-a", "Blue"), ("sample-b", "Orange"))
        ],
    }


SAMPLE_SETTINGS = {
    "providers": [
        {"id": "fixture", "label": "Offline", "selected": "demo", "choices": [
            {"id": "demo", "label": "Demo"}, {"id": "second", "label": "Second"},
        ]},
    ],
    "keys": {"fixture": {"slots": []}}, "keyError": "", "customModels": [],
    "checkpoint": {"checkpoint": "Offline sample"},
}
ACTIONS = {
    "proteina": {"label": "Generation"},
    "checkpoints": {
        "selected": "first",
        "choices": [{"id": "first", "label": "Blue"}, {"id": "second", "label": "Orange"}],
        "note": "Offline sample",
    },
    "designs": [{"id": "alternate", "label": "Alternate"}],
    "screens": [{"id": "preview", "label": "Preview"}],
    "refolds": [], "validation": [], "results": [{"id": "summary", "label": "Summary"}],
}


class SampleHandler(serve.Handler):
    def _run_folder(self, run_id: str) -> Path:
        if self.server.table_folder and run_id == "sample-a":
            return self.server.table_folder
        raise FileNotFoundError

    def do_GET(self) -> None:
        path = self.path.partition("?")[0]
        if self.headers.get_all("Host") != [self.server.host]:
            self.send_error(HTTPStatus.FORBIDDEN)
        elif path == "/ui-check":
            with self.server.notes:
                self._json({
                    "fixture": "two-sample-panels", "requests": self.server.calls,
                    "temporaryPreferences": self.server.model_store,
                    "statusReads": self.server.status_reads,
                    "cancels": self.server.cancels,
                    "disease": self.server.workflow.events, "longevity": self.server.longevity_workflow.events,
                })
        elif path in ("/api/library", "/api/settings", "/api/starts") and "offline" in self.server.faults:
            self._json({"error": "Local request failed."}, HTTPStatus.SERVICE_UNAVAILABLE)
        elif path == "/api/starts" and "legacy" in self.server.faults:
            self._json({"error": "Unavailable"}, HTTPStatus.NOT_FOUND)
        elif path == "/api/starts" and "delay-starts" in self.server.faults:
            sleep(1.2)
            self._json(ACTIONS)
        elif path == "/api/workflow" and "unreachable" in self.server.faults:
            self._json({"error": "Sample unavailable"}, HTTPStatus.SERVICE_UNAVAILABLE)
        elif path == "/api/starts":
            self._json(ACTIONS)
        elif path == "/api/plan":
            self._json({"screens": [{"id": "preview", "installed": True, "recommended": False}]})
        elif path == "/api/start-status":
            self._start_status()
        elif path == "/api/library":
            self._json(examples())
        elif self.server.table_folder and path.startswith("/api/reports/sample-a"):
            super().do_GET()
        elif path.startswith("/api/reports/"):
            self._json({"reports": []})
        elif path == "/api/machines":
            self._json({"system": "Demo", "processors": 2, "hosts": []})
        elif path == "/api/settings" and self.server.model_store:
            with self.server.settings_lock:
                providers = serve._preferred_models()
            self._json({
                **SAMPLE_SETTINGS,
                "conditionalModelUpdates": True,
                "providers": providers,
                "keys": {item["id"]: {"slots": []} for item in providers},
            })
        elif path == "/api/settings" and "sample-defaults" in self.server.faults:
            # Two offline menus. Writes remain blocked by this fixture.
            self._json({
                **SAMPLE_SETTINGS,
                "conditionalModelUpdates": True,
                "providers": [
                    {**SAMPLE_SETTINGS["providers"][0], "id": name, "label": label,
                     "choices": [*SAMPLE_SETTINGS["providers"][0]["choices"], {"id": "third", "label": "Third"}]}
                    for name, label in (("first", "Sample A"), ("other", "Sample B"))
                ],
                "keys": {"first": {"slots": []}, "other": {"slots": []}},
            })
        elif path == "/api/settings" and "sample-account" in self.server.faults:
            # Display-only metadata. No key store, external client or provider requests.
            self._json({
                **SAMPLE_SETTINGS,
                "providers": [{**SAMPLE_SETTINGS["providers"][0], "id": "openai", "label": "Offline account"}],
                "keySaveReceipts": "key-receipts" in self.server.faults,
                "customModelReceipts": "key-receipts" in self.server.faults,
                "keys": {"openai": {"slots": [{"model": "demo"}], "revision": "offline-1"}},
            })
        elif path == "/api/settings":
            self._json(SAMPLE_SETTINGS)
        elif path in ("/api/ai/providers", "/api/ai/presets"):
            self._json({"providers": [], "presets": []})
        elif path == "/":
            page, mime = serve.STATIC["/"]
            html, _ = serve._asset(page, serve._version(page))
            self._send(html.replace(b"<title>", "<title>UI test · ".encode(), 1), mime)
        elif path in serve.STATIC or path in serve.BUNDLES or path in {
            "/api/locale/fr-CA", "/api/generation-report", "/api/workflow", "/assets/secondary.js",
        } or serve.live_target(self.path) is not None:
            super().do_GET()
        else:
            self.send_error(HTTPStatus.NOT_FOUND)

    def do_POST(self) -> None:
        if self.path == "/api/models" and self.server.model_store:
            return super().do_POST()
        if self.path in ("/api/workflow", "/api/workflow/stop") or (
            (target := serve.live_target(self.path)) is not None and serve.panel_request(target)[1] == "/"
        ):
            return super().do_POST()
        if (
            self.path not in ("/ui-check", "/api/start", "/api/start-cancel", "/api/directories")
            or self.headers.get("X-Game-UI") != "1"
            or self.headers.get("Origin") != self.server.origin or self.headers.get_all("Host") != [self.server.host]
        ):
            self.send_error(HTTPStatus.FORBIDDEN)
            return
        data = self._read_json(limit=4096)
        if self.path == "/api/directories":
            # Opening Structures requests a folder listing. Never resolve
            # a path or inspect anything on the machine during this test.
            self._json({
                "out_dir": "sample-output", "download_dir": "sample-output",
                "generation_archive": "sample-archive", "query": "", "selected": "",
                "entries": [], "reports": [], "hint": "Empty sample folder.",
            })
            return
        if self.path == "/ui-check":
            self.server.faults = set(data.get("faults", []))
            self.server.status_reads = 0
            self.server.cancels.clear()
            self.server.cancelled = False
            if "hold-2" in self.server.faults:
                self.server.release_reply.clear()
            else:
                self.server.release_reply.set()
            if "counts" in data:
                for panel in (self.server.workflow, self.server.longevity_workflow):
                    if data["counts"]:
                        panel.counts.set()
                    else:
                        panel.counts.clear()
            if owner := data.get("release"):
                self.server.workflow_for(owner).release.set()
            if data.get("clear"):
                with self.server.notes:
                    self.server.calls.clear()
            self._json({"ok": True})
            return
        if self.path == "/api/start-cancel":
            self._cancel(data)
            return
        with self.server.notes:
            keys = ("kind", "runId", "method", "checkpoint", "generations")
            self.server.calls.append({k: data[k] for k in keys if k in data})
            index = len(self.server.calls)
        faults = self.server.faults
        if "slow" in faults:
            sleep(0.8)
        if index == 2 and "hold-2" in faults:
            self.server.release_reply.wait(timeout=60)
            # Disconnected clients have already stopped waiting.
            self.close_connection = True
        elif index == 2 and "long-2" in faults:
            self._json({"error": "Sample " + "x" * 450 + "."}, HTTPStatus.BAD_REQUEST)
        elif f"refuse-{index}" in faults:
            self._json({"error": "Sample refused."}, HTTPStatus.BAD_REQUEST)
        elif f"lost-{index}" in faults:
            self.close_connection = True
        elif f"empty-{index}" in faults:
            self._json({})
        elif "fail-start" in faults:
            self._json({"sentence": "That did not start.", "state": "failed"})
        elif faults.intersection({"finish-1", "fail-run", "sticky-running"}):
            self._json({"sentence": f"Sample reply {index}.", "state": "running", "job": "job-1"})
        else:
            self._json({"sentence": f"Sample reply {index}."})

    def _start_status(self) -> None:
        origin = self.headers.get("Origin")
        if origin is not None and origin != self.server.origin:
            self._json({"error": "This action is available from the local game UI."}, HTTPStatus.FORBIDDEN)
            return
        job = parse_qs(self.path.partition("?")[2], max_num_fields=2).get("job", [""])[0]
        if job != "job-1":
            self._json(
                {"error": "That start is no longer on this page. Check the results before trying again."},
                HTTPStatus.NOT_FOUND,
            )
            return
        with self.server.notes:
            self.server.status_reads += 1
            read = self.server.status_reads
        faults = self.server.faults
        if self.server.cancelled:
            self._json({"state": "failed", "sentence": "The run stopped before it finished."})
        elif "sticky-running" in faults:
            self._json({"state": "running"})
        elif "fail-run" in faults and read >= 2:
            self._json({"state": "failed", "sentence": "The run stopped before it finished."})
        elif "finish-1" in faults and read >= 2:
            self._json({"state": "finished", "sentence": "Finished."})
        elif faults.intersection({"finish-1", "fail-run"}):
            self._json({"state": "running"})
        else:
            self._json({"state": "finished", "sentence": "Finished."})

    def _cancel(self, data: dict) -> None:
        job = data.get("job") if isinstance(data, dict) else None
        if job != "job-1":
            self._json(
                {"error": "That start is no longer on this page. Check the results before trying again."},
                HTTPStatus.NOT_FOUND,
            )
            return
        with self.server.notes:
            self.server.cancels.append(job)
            self.server.cancelled = True
            self.server.faults.discard("sticky-running")
        self._json({"state": "failed", "sentence": "The run stopped before it finished."})


def sample_tables(folder: Path) -> Path:
    metrics = folder / "inference_metrics"
    metrics.mkdir()
    with (metrics / "per_example_metrics.csv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["id", "account", *[f"field{i}" for i in range(3, 58)]])
        for i in range(1, 561):
            last = {1: "École", 560: 'Été, "end"\r\nline'}.get(i, "value")
            writer.writerow([f"row{i}", "private field", *(["x"] * 54), last])
    (metrics / "aggregated_metrics.csv").write_bytes(b"id,note\nsecond,other\n")
    return folder


def run(port: int, *, tables: bool = False, model_store: bool = False) -> None:
    with (
        tempfile.TemporaryDirectory(prefix="panel-check-") as folder,
        patch.dict(os.environ, {"RFD4_KEY_DIR": str(Path(folder) / "preferences")}),
        serve.GameServer(port) as server,
    ):
        serve.REPOSITORY = ui.STRUCTURE_REPOSITORY = Path(folder)
        server.RequestHandlerClass = SampleHandler
        server.model_store = model_store
        server.table_folder = sample_tables(Path(folder)) if tables else None
        server.workflow, server.longevity_workflow = SampleForms(), SampleForms()
        server.notes, server.calls, server.faults, server.status_reads = Lock(), [], set(), 0
        server.cancels, server.cancelled = [], False
        server.release_reply = Event()
        print(server.origin, flush=True)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
        finally:
            server.release_reply.set()
            server.workflow.dispose()
            server.longevity_workflow.dispose()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=4195)
    parser.add_argument("--tables", action="store_true", help="Include a temporary 560-row CSV archive.")
    parser.add_argument("--model-store", action="store_true", help="Allow model defaults only in temporary storage.")
    args = parser.parse_args()
    run(args.port, tables=args.tables, model_store=args.model_store)
