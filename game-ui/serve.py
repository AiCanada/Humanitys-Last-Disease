"""Run the standalone tactical UI on the local machine."""

from __future__ import annotations

import argparse
import hmac
import json
import os
import platform
import re
import secrets
from contextlib import suppress
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Lock

import yaml
import zstandard
from library import scan_library

from reports import list_reports, read_report
from rfproteina.disease.home_start import (
    checkpoint_choices,
    offerings,
    plan_for,
    start_design,
    start_proteina,
    start_refold,
    start_results,
    start_screen,
    start_validation,
    usable_checkpoint,
)
from rfproteina.disease.key_store import KeySlot, load_key_slots, load_model_choices, save_key_slots, save_model_choices
from rfproteina.disease.machines import discover_remote_machines
from rfproteina.disease.research import (
    PROVIDER_LABELS,
    checked_key,
    complete_chat,
    is_offered_model,
    key_for_model,
    model_choices,
    panel_model,
)
from rfproteina.disease.secondary_structure import SECONDARY_STRUCTURE_SCRIPT, secondary_structure_view

UI = Path(__file__).resolve().parent
REPOSITORY = UI.parent
PROVIDERS = dict(PROVIDER_LABELS)
HOST = "127.0.0.1"
BODY_LIMIT = 16_384
AI_MESSAGE_LIMIT = 12_000
AI_SYSTEM_MESSAGE = "You are a general-purpose assistant. Follow your safety policies and answer the user's message."
STATIC = {
    "/": (UI / "index.html", "text/html; charset=utf-8"),
    "/game.css": (UI / "game.css", "text/css; charset=utf-8"),
    "/game.js": (UI / "game.js", "application/javascript; charset=utf-8"),
    "/viewer.js": (UI / "viewer.js", "application/javascript; charset=utf-8"),
    "/movie.js": (UI / "movie.js", "application/javascript; charset=utf-8"),
    "/mp4.js": (UI / "mp4.js", "application/javascript; charset=utf-8"),
    "/records.js": (UI / "records.js", "application/javascript; charset=utf-8"),
    "/assets/cage.json": (UI / "assets/cage.json", "application/json; charset=utf-8"),
    "/assets/instruments.js": (UI / "assets/instruments.js", "application/javascript; charset=utf-8"),
    "/assets/atomic-view.webp": (UI / "assets/atomic-view.webp", "image/webp"),
    "/assets/favicon.svg": (REPOSITORY / "website/assets/favicon.svg", "image/svg+xml"),
    "/assets/3dmol.js": (REPOSITORY / "website/vendor/3Dmol-min.js", "application/javascript; charset=utf-8"),
    "/assets/plex-mono.woff2": (REPOSITORY / "docs/_static/fonts/IBMPlexMono-Regular.woff2", "font/woff2"),
}
CSP = (
    "default-src 'none'; script-src 'self'; style-src 'self' 'unsafe-inline'; "
    "img-src 'self' data: blob:; font-src 'self'; connect-src 'self'; media-src blob:; "
    "base-uri 'none'; form-action 'none'; frame-ancestors 'none'"
)


class RequestError(Exception):
    def __init__(self, status: HTTPStatus, message: str):
        super().__init__(message)
        self.status = status


def _preferred_models() -> list[dict]:
    saved = load_model_choices()
    return [
        {
            "id": provider,
            "label": label,
            "selected": panel_model(provider, saved),
            "choices": [{"id": name, "label": display} for name, display in model_choices(provider)],
        }
        for provider, label in PROVIDER_LABELS
    ]


def _generation_model() -> dict[str, str]:
    path = REPOSITORY / "configs/inference.yaml"
    config = yaml.safe_load(path.read_text(encoding="utf-8"))
    source = config.get("hf_ckpt_path")
    revision = config.get("hf_ckpt_revision")
    hub_id = source if isinstance(source, str) and re.fullmatch(r"[\w-]+/[\w.-]+", source) else ""
    return {
        "checkpoint": hub_id or "Native checkpoint",
        "revision": revision[:12] if hub_id and isinstance(revision, str) else "",
    }


class GameServer(ThreadingHTTPServer):
    def __init__(self, port: int, modified_ckpt: Path | None = None):
        super().__init__((HOST, port), Handler)
        self.modified_ckpt = usable_checkpoint(modified_ckpt)
        self.host = f"{HOST}:{self.server_port}"
        self.origin = f"http://{self.host}"
        self.settings_lock = Lock()
        self.library_lock = Lock()
        self.pdf_lock = Lock()
        self.ai_lock = Lock()
        self.revision_secret = secrets.token_bytes(32)
        self.structures = {}
        self.runs = {}
        self.start_lock = Lock()

    def revision(self, provider: str, slots: tuple[KeySlot, ...]) -> str:
        state = json.dumps([provider, [(slot.model, slot.secret) for slot in slots]]).encode()
        return hmac.digest(self.revision_secret, state, "sha256").hex()

    def keys(self, all_slots: dict[str, tuple[KeySlot, ...]]) -> dict:
        return {
            provider: {
                "slots": [{"model": slot.model} for slot in all_slots.get(provider, ())],
                "revision": self.revision(provider, all_slots.get(provider, ())),
            }
            for provider in PROVIDERS
        }

    def update_key(self, data: dict) -> dict:
        provider = data.get("provider")
        mode = data.get("mode")
        model = data.get("model", "")
        secret = data.get("secret", "")
        revision = data.get("revision")
        if not isinstance(provider, str) or provider not in PROVIDERS or mode not in ("add", "edit", "remove"):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Select a provider and key action.")
        if not isinstance(model, str) or not isinstance(secret, str) or not isinstance(revision, str):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Invalid key settings.")
        secret = secret.strip()
        if len(secret) > 8192 or (secret and not secret.strip("*•")):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Enter an API key value.")
        with self.settings_lock:
            all_slots = load_key_slots()
            previous = all_slots.get(provider, ())
            if not revision.isascii() or not hmac.compare_digest(revision, self.revision(provider, previous)):
                raise RequestError(HTTPStatus.CONFLICT, "Saved keys changed. Reload the provider and try again.")

            rows = list(previous)
            if mode == "add":
                if not secret:
                    raise RequestError(HTTPStatus.BAD_REQUEST, "Enter an API key value.")
                self._validate_model(provider, model, allow_any=True)
                rows.append(KeySlot(secret, model))
            else:
                index = data.get("index")
                if type(index) is not int or not 0 <= index < len(rows):
                    raise RequestError(HTTPStatus.BAD_REQUEST, "Select an existing key.")
                if mode == "remove":
                    rows.pop(index)
                else:
                    saved = rows[index]
                    if model != saved.model:
                        self._validate_model(provider, model, allow_any=True)
                    rows[index] = KeySlot(secret or saved.secret, model)
            all_slots[provider] = tuple(rows)
            if tuple(rows) != previous:
                save_key_slots(all_slots)
            return self.keys(all_slots)

    def update_models(self, data: dict) -> list[dict]:
        if not data or any(provider not in PROVIDERS for provider in data):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Select a research model.")
        for provider, choice in data.items():
            if choice not in tuple(model_id for model_id, _ in model_choices(provider)):
                raise RequestError(HTTPStatus.BAD_REQUEST, "Select a default research model offered for this provider.")
        with self.settings_lock:
            save_model_choices(data)
            return _preferred_models()

    @staticmethod
    def _validate_model(provider: str, model: object, *, allow_any: bool = False) -> None:
        if not isinstance(model, str) or not ((allow_any and model == "") or is_offered_model(provider, model)):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Select a model offered for this provider.")


class Handler(BaseHTTPRequestHandler):
    server: GameServer

    def do_GET(self) -> None:
        try:
            self._check_host()
            path = self.path.split("?", 1)[0]
            if path in STATIC:
                file_path, mime = STATIC[path]
                self._send(file_path.read_bytes(), mime)
            elif path == "/assets/secondary.js":
                self._send(SECONDARY_STRUCTURE_SCRIPT.encode(), "application/javascript; charset=utf-8")
            elif path == "/api/settings":
                self._settings()
            elif path == "/api/ai/providers":
                self._ai_providers()
            elif path == "/api/library":
                folders = {}
                catalog, structures = scan_library(REPOSITORY, run_folders=folders)
                with self.server.library_lock:
                    self.server.structures = structures
                    self.server.runs = folders
                self._json(catalog)
            elif path.startswith("/api/structure/"):
                self._structure(path.removeprefix("/api/structure/"))
            elif path.startswith("/api/view/"):
                self._structure(path.removeprefix("/api/view/"), display=True)
            elif path.startswith("/api/reports/"):
                self._reports(path.removeprefix("/api/reports/"))
            elif path == "/api/starts":
                self._json({**offerings(), "checkpoints": checkpoint_choices(self.server.modified_ckpt)})
            elif path == "/api/plan":
                self._plan()
            elif path == "/api/machines":
                self._json(
                    {"system": platform.system(), "processors": os.cpu_count(), "hosts": discover_remote_machines()}
                )
            else:
                self._json({"error": "Resource unavailable."}, HTTPStatus.NOT_FOUND)
        except RequestError as error:
            self._json({"error": str(error)}, error.status)
        except FileNotFoundError:
            self._json({"error": "Resource unavailable."}, HTTPStatus.NOT_FOUND)
        except (OSError, ValueError, yaml.YAMLError):
            self._json({"error": "Local data could not be read."}, HTTPStatus.INTERNAL_SERVER_ERROR)

    def do_POST(self) -> None:
        try:
            self._check_host()
            if self.path not in ("/api/keys", "/api/models", "/api/pdf", "/api/start", "/api/ai/message"):
                raise RequestError(HTTPStatus.NOT_FOUND, "Resource unavailable.")
            if self.headers.get("Origin") != self.server.origin or self.headers.get("X-Game-UI") != "1":
                raise RequestError(HTTPStatus.FORBIDDEN, "This action is available from the local game UI.")
            data = self._read_json()
            if self.path == "/api/pdf":
                self._export_pdf(data)
            elif self.path == "/api/start":
                self._start(data)
            elif self.path == "/api/ai/message":
                self._ai_message(data)
            elif self.path == "/api/keys":
                self._json({"keys": self.server.update_key(data)})
            else:
                self._json({"providers": self.server.update_models(data)})
        except RequestError as error:
            self._json({"error": str(error)}, error.status)
        except (OSError, ValueError):
            self._json(
                {"error": "Settings could not be saved. Check the local settings store."},
                HTTPStatus.INTERNAL_SERVER_ERROR,
            )

    def _settings(self) -> None:
        with self.server.settings_lock:
            providers = _preferred_models()
            try:
                keys = self.server.keys(load_key_slots())
                key_error = ""
            except (OSError, ValueError):
                keys = None
                key_error = "The encrypted key store could not be read."
        self._json({"providers": providers, "keys": keys, "keyError": key_error, "checkpoint": _generation_model()})

    def _ai_settings(self) -> tuple[dict[str, str], dict[str, tuple[KeySlot, ...]]]:
        with self.server.settings_lock:
            try:
                return load_model_choices(), load_key_slots()
            except (OSError, ValueError):
                raise RequestError(
                    HTTPStatus.INTERNAL_SERVER_ERROR, "AI settings could not be read. Check Power-Ups."
                ) from None

    def _ai_providers(self) -> None:
        models, slots = self._ai_settings()
        configured = []
        for provider, label in PROVIDER_LABELS:
            model = panel_model(provider, models)
            try:
                checked_key(provider, key_for_model(provider, model, key_slots=slots))
            except ValueError:
                continue
            configured.append({"id": provider, "label": label, "model": model})
        self._json({"providers": configured})

    def _ai_message(self, data: dict) -> None:
        provider, model, message = data.get("provider"), data.get("model"), data.get("message")
        if (
            data.keys() != {"provider", "model", "message"}
            or not isinstance(provider, str)
            or provider not in PROVIDERS
            or not isinstance(model, str)
            or not is_offered_model(provider, model)
            or not isinstance(message, str)
            or not message.strip()
        ):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Select an AI provider and enter a message.")
        try:
            size = len(message.encode("utf-8"))
        except UnicodeError:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Enter a valid text message.") from None
        if size > AI_MESSAGE_LIMIT:
            raise RequestError(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, "The message exceeds 12,000 UTF-8 bytes.")

        models, slots = self._ai_settings()
        if model != panel_model(provider, models):
            raise RequestError(
                HTTPStatus.CONFLICT, "The provider model changed. Refresh the AI settings and try again."
            )
        try:
            key = checked_key(provider, key_for_model(provider, model, key_slots=slots))
        except ValueError:
            raise RequestError(
                HTTPStatus.CONFLICT, "Set a valid API key for the selected provider in Power-Ups."
            ) from None
        if not self.server.ai_lock.acquire(blocking=False):
            raise RequestError(HTTPStatus.TOO_MANY_REQUESTS, "An AI message is already being sent.")
        try:
            reply = complete_chat(
                provider, AI_SYSTEM_MESSAGE, message, api_keys={provider: key}, chat_models={provider: model}
            )
        except (OSError, ValueError):
            raise RequestError(
                HTTPStatus.BAD_GATEWAY, "The selected AI could not answer. Check its API key and model settings."
            ) from None
        finally:
            self.server.ai_lock.release()
        self._json({"provider": provider, "model": model, "reply": reply.replace(key, "[redacted]")})

    def _run_folder(self, run_id: str) -> Path:
        with self.server.library_lock:
            folder = self.server.runs.get(run_id)
        if folder is None or folder.resolve(strict=True) != folder or not folder.is_dir():
            raise FileNotFoundError
        return folder

    def _export_pdf(self, data: dict) -> None:
        ids, title = data.get("runs"), data.get("title", "")
        review, benchmarks = data.get("review", True), data.get("benchmarks", True)
        if (
            not isinstance(ids, list)
            or not ids
            or not all(isinstance(item, str) for item in ids)
            or len(set(ids)) != len(ids)
            or not isinstance(title, str)
            or len(title) > 120
            or not isinstance(review, bool)
            or not isinstance(benchmarks, bool)
        ):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Check the selected runs and report settings.")
        try:
            folders = [self._run_folder(run_id) for run_id in ids]
        except OSError as error:
            raise RequestError(HTTPStatus.NOT_FOUND, "Refresh the archive and select the runs again.") from error
        try:
            from report_export import render_saved_pdf

            with self.server.pdf_lock:
                payload = render_saved_pdf(folders, title=title.strip(), review_layout=review, benchmarks=benchmarks)
            if not payload.startswith(b"%PDF-") or not payload.rstrip().endswith(b"%%EOF"):
                raise ValueError
        except Exception as error:
            raise RequestError(
                HTTPStatus.UNPROCESSABLE_ENTITY, "The report maker could not read the selected runs or render the PDF."
            ) from error
        self._send(payload, "application/pdf")

    def _plan(self) -> None:
        from urllib.parse import parse_qs

        query = parse_qs(self.path.split("?", 1)[1] if "?" in self.path else "", max_num_fields=4)
        run_id = query.get("runId", [""])[0]
        if not isinstance(run_id, str) or not run_id:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Select a saved run.")
        try:
            folder = self._run_folder(run_id)
            listed = plan_for(folder)
        except (FileNotFoundError, OSError) as error:
            raise RequestError(HTTPStatus.NOT_FOUND, "Refresh the archive and select the run again.") from error
        except ValueError as error:
            raise RequestError(HTTPStatus.BAD_REQUEST, str(error)) from error
        self._json(listed)

    def _start(self, data: dict) -> None:
        if set(data) - {"kind", "method", "runId", "checkpoint"}:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose something this page can run.")
        kind = data.get("kind")
        method = data.get("method", "")
        run_id = data.get("runId")
        checkpoint = data.get("checkpoint", "original")
        known = {"proteina", "screen", "refold", "design", "results", "validation"}
        if kind not in known or not isinstance(method, str) or not isinstance(run_id, str):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose something this page can run.")
        if kind == "proteina" and method:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose something this page can run.")
        if kind != "proteina" and not method:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose something this page can run.")
        if "checkpoint" in data and kind not in {"proteina", "design"}:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose something this page can run.")
        if not isinstance(checkpoint, str) or checkpoint not in {"original", "modified"}:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose Original RFD4 or Modified Low Toxic.")
        try:
            folder = self._run_folder(run_id)
        except (FileNotFoundError, OSError) as error:
            raise RequestError(HTTPStatus.NOT_FOUND, "Refresh the archive and select the run again.") from error
        if not self.server.start_lock.acquire(blocking=False):
            raise RequestError(HTTPStatus.CONFLICT, "A start is already running.")
        try:
            if kind == "proteina":
                sentence = start_proteina(folder, model=checkpoint, modified_ckpt=self.server.modified_ckpt)
            elif kind == "design":
                sentence = start_design(folder, method, model=checkpoint, modified_ckpt=self.server.modified_ckpt)
            elif kind == "screen":
                sentence = start_screen(folder, method)
            elif kind == "refold":
                sentence = start_refold(folder, method)
            elif kind == "results":
                sentence = start_results(folder, method)
            else:
                sentence = start_validation(folder, method)
        except ValueError as error:
            raise RequestError(HTTPStatus.BAD_REQUEST, str(error)) from error
        finally:
            self.server.start_lock.release()
        self._json({"sentence": sentence})

    def _reports(self, route: str) -> None:
        run_id, separator, document_id = route.partition("/")
        folder = self._run_folder(run_id)
        try:
            if not separator:
                self._json({"reports": list_reports(folder)})
                return
            data, mime = read_report(folder, document_id)
            self._send(data, mime)
        except ValueError as error:
            raise RequestError(HTTPStatus.UNPROCESSABLE_ENTITY, "This report could not be displayed.") from error

    def _structure(self, identifier: str, *, display: bool = False) -> None:
        with self.server.library_lock:
            structure = self.server.structures.get(identifier)
        if structure is None:
            raise FileNotFoundError
        try:
            raw = structure.coordinates()
            if display:
                text = raw.decode("utf-8")
                self._json({"cif": text, **secondary_structure_view(text)})
            else:
                self._send(raw, "text/plain; charset=utf-8")
        except (EOFError, zstandard.ZstdError) as error:
            raise RequestError(HTTPStatus.UNPROCESSABLE_ENTITY, "The structure could not be decoded.") from error

    def _check_host(self) -> None:
        if self.headers.get("Host") != self.server.host:
            raise RequestError(HTTPStatus.FORBIDDEN, "Open the loopback address printed by the launcher.")

    def _read_json(self) -> dict:
        if self.headers.get_content_type() != "application/json":
            raise RequestError(HTTPStatus.UNSUPPORTED_MEDIA_TYPE, "Send JSON settings.")
        length = self.headers.get("Content-Length", "")
        if not length.isascii() or not length.isdecimal() or len(length) > 5 or int(length) > BODY_LIMIT:
            raise RequestError(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, "Invalid settings request length.")
        try:
            data = json.loads(self.rfile.read(int(length)))
        except (UnicodeError, ValueError) as error:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Invalid settings request.") from error
        if not isinstance(data, dict):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Invalid settings request.")
        return data

    def _json(self, value: object, status: HTTPStatus = HTTPStatus.OK) -> None:
        self._send(json.dumps(value).encode(), "application/json; charset=utf-8", status)

    def _send(self, data: bytes, mime: str, status: HTTPStatus = HTTPStatus.OK) -> None:
        self.send_response(status)
        self.send_header("Content-Type", mime)
        if mime == "application/pdf":
            self.send_header("Content-Disposition", 'attachment; filename="generation-report.pdf"')
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Security-Policy", CSP)
        self.send_header("Cross-Origin-Resource-Policy", "same-origin")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.end_headers()
        with suppress(BrokenPipeError, ConnectionResetError, ConnectionAbortedError):
            self.wfile.write(data)

    def log_message(self, _format: str, *_args) -> None:
        pass


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=4174, help="Loopback port for the game UI")
    parser.add_argument(
        "--modified-ckpt",
        type=Path,
        default=None,
        help="Disease checkpoint file. When that file is present, Home can generate with Modified Low Toxic.",
    )
    args = parser.parse_args()
    modified = usable_checkpoint(args.modified_ckpt)
    if args.modified_ckpt is not None and modified is None:
        print(
            "Modified Low Toxic needs a checkpoint file, so Original RFD4 is the model this page can generate with.",
            flush=True,
        )
    with GameServer(args.port, modified) as server:
        print(f"PROJECT H.U.M.A.N game UI · {server.origin}/", flush=True)
        with suppress(KeyboardInterrupt):
            server.serve_forever()


if __name__ == "__main__":
    main()
