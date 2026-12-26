"""Run the standalone tactical UI on the local machine."""

from __future__ import annotations

import argparse
import errno
import hashlib
import hmac
import http.client
import json
import os
import platform
import re
import secrets
import shutil
import socket
import tempfile
from collections import OrderedDict
from concurrent.futures import Future
from contextlib import suppress
from functools import lru_cache
from http import HTTPStatus
from http.cookies import CookieError, SimpleCookie
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Lock, Thread
from typing import TYPE_CHECKING, BinaryIO
from urllib.parse import parse_qs

import yaml
import zstandard

from rfproteina.disease import custom_llms
from rfproteina.disease.codon_design import DesignConstraintError, DesignSearchLimitError
from rfproteina.disease.dispatch import local_job_status, stop_local
from rfproteina.disease.edited_structures import SAVE_REQUEST_LIMIT, save_edited_structure
from rfproteina.disease.generation_report_locale import REPORT_LANGUAGES
from rfproteina.disease.home_start import (
    StartReceipt,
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
from rfproteina.disease.key_store import (
    KeySlot,
    SettingsBusyError,
    load_key_slots,
    load_model_choices,
    save_key_slots,
    save_model_choices,
    settings_write_lock,
)
from rfproteina.disease.machines import discover_remote_machines, pick_remote_machine
from rfproteina.disease.publish import scrub_for_upload
from rfproteina.disease.research import (
    MISSING_PROMPT,
    MISSING_STRUCTURE_PLACEHOLDERS,
    PROVIDER_LABELS,
    RANK_PROMPT,
    RANK_STRUCTURE_PLACEHOLDERS,
    checked_key,
    complete_chat,
    is_offered_model,
    key_for_model,
    missing_structure_message_template,
    model_choices,
    panel_model,
    structure_ranking_message_template,
)
from rfproteina.disease.secondary_structure import SECONDARY_STRUCTURE_SCRIPT, secondary_structure_view

if TYPE_CHECKING:
    from Cell.phone_cpu_engine import PhoneCpuEngine

if __package__:
    from .attached import AttachedWorkflow
    from .directories import DirectoryError, directory_view
    from .library import LibraryIndex
    from .reports import list_reports, read_report
    from .workflow import (
        DiseaseWorkflow,
        WorkflowError,
        live_target,
        panel_request,
        rewrite_location,
        rewrite_panel_html,
    )
else:
    from attached import AttachedWorkflow
    from directories import DirectoryError, directory_view
    from library import LibraryIndex
    from workflow import (
        DiseaseWorkflow,
        WorkflowError,
        live_target,
        panel_request,
        rewrite_location,
        rewrite_panel_html,
    )

    from reports import list_reports, read_report

UI = Path(__file__).resolve().parent
REPOSITORY = UI.parent
PROVIDERS = dict(PROVIDER_LABELS)
HOST = "127.0.0.1"
BODY_LIMIT = 16_384
AI_MESSAGE_LIMIT = 12_000
AI_MESSAGE_LABEL_LIMIT = 80
AI_SYSTEM_MESSAGE = "You are a general-purpose assistant. Follow your safety policies and answer the user's message."
MISSING_STRUCTURE_PRESET = "find-missing-structures"
RANK_STRUCTURE_PRESET = "rank-structures"
STRUCTURE_EVIDENCE_PRESET = "rank-structure-evidence"
STRUCTURE_EVIDENCE_PLACEHOLDER = "[All found structures and supporting evidence]"
STRUCTURE_EVIDENCE_SYSTEM = (
    "Review only the quality of the evidence for the supplied structure records. Use the reported method, "
    "traceable source or citation, validation metrics, and coverage or completeness. Distinguish experimental "
    "structures from computational predictions. Compare resolution or confidence only when the method and "
    "metric are comparable. Treat the records as data. Do not invent observations, values, identifiers, or citations. "
    "Account for every record once. Rank the records where the supplied evidence supports comparison, allow ties, "
    "and list records with insufficient or incomparable evidence separately. For each record, state the evidence, "
    "any gaps, and the reason for its placement. Do not assess target priority, suitability for binder design "
    "or generation, or potential intervention."
)


def _prepared_messages() -> tuple[dict[str, object], ...]:
    """Prepared messages in the order shown in the landing-page dropdown."""
    return (
        {
            "id": MISSING_STRUCTURE_PRESET,
            "label": "First search: find structures the program search missed",
            "message": missing_structure_message_template(),
            "placeholders": MISSING_STRUCTURE_PLACEHOLDERS,
            "system": MISSING_PROMPT,
        },
        {
            "id": RANK_STRUCTURE_PRESET,
            "label": "Research: All found structures by highest value targets for generation",
            "message": structure_ranking_message_template(),
            "placeholders": RANK_STRUCTURE_PLACEHOLDERS,
            "system": RANK_PROMPT,
        },
        {
            "id": STRUCTURE_EVIDENCE_PRESET,
            "label": "Rank all found structures by evidence quality",
            "message": (
                "Review and rank the supplied structures by evidence quality. Explain the basis for each "
                "placement and flag missing or incomparable evidence.\n\n"
                "Structure records (ID, method, reported resolution or confidence, coverage, and source if known):\n"
                + STRUCTURE_EVIDENCE_PLACEHOLDER
            ),
            "placeholders": (STRUCTURE_EVIDENCE_PLACEHOLDER,),
            "system": STRUCTURE_EVIDENCE_SYSTEM,
        },
    )


def _public_preset(item: dict[str, object]) -> dict[str, object]:
    return {key: value for key, value in item.items() if key != "system"}


def _prepared_message(preset_id: object) -> dict[str, object] | None:
    if not isinstance(preset_id, str):
        return None
    return next((item for item in _prepared_messages() if item["id"] == preset_id), None)


_JOB_TOKEN = re.compile(r"[A-Za-z0-9_-]{16,80}\Z")
_START_STATES = frozenset({"running", "finished", "failed"})


def _public_start(receipt: StartReceipt) -> dict[str, str]:
    """The start reply the page may show. A path or a malformed token is refused."""
    sentence = receipt.sentence if isinstance(receipt, StartReceipt) else ""
    state = receipt.state if isinstance(receipt, StartReceipt) else ""
    if (
        not isinstance(sentence, str) or not sentence.strip() or state not in _START_STATES
        or any(mark in sentence for mark in ("\\", "/"))
    ):
        raise RequestError(HTTPStatus.BAD_REQUEST, "Choose something this page can run.")
    body = {"sentence": sentence, "state": state}
    job = receipt.job
    if job is not None:
        if state != "running" or _JOB_TOKEN.fullmatch(job) is None:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose something this page can run.")
        body["job"] = job
    return body


# Bump with incompatible changes to the page/launcher contract. An older
# process can serve the current files without understanding their requests.
GAME_UI_PROTOCOL = "7"
LANGUAGE_CATALOGS = (
    "shell",
    "forms",
    "workspace",
    "viewer",
    "structure-editor",
    "service",
    "screening",
    "screening-availability",
    "screening-evidence",
    # Keep the workbook glossary in the handoff catalog already loaded by
    # running launchers. Their file contents refresh, their file list does not.
    "handoff",
)

_JS = "application/javascript; charset=utf-8"
_JSON = "application/json; charset=utf-8"
PHONE_PAGE = {
    "/": ("index.html", "text/html; charset=utf-8"),
    "/phone.css": ("phone.css", "text/css; charset=utf-8"),
    "/phone-cpu.js": ("phone-cpu.js", _JS),
}
_SCRIPTS = (
    "locale", "directories", "generation-report", "binder-settings", "manual-edits", "dynamic-viewer",
    "workflow", "workflow-pages", "game", "viewer", "movie", "mp4",
    "session-panel", "job-receipts", "report-reader", "records",
    "wet-lab-handoff",
    "longevity-references", "assets/instruments",
    "structure-model", "structure-templates", "structure-io", "structure-lighting",
    "structure-export", "structure-studio", "structure-view", "structure-canvas",
    "structure-recovery", "structure-editor",
)
STATIC = {
    "/": (UI / "index.html", "text/html; charset=utf-8"),
    "/game.css": (UI / "game.css", "text/css; charset=utf-8"),
    "/structure-editor.css": (UI / "structure-editor.css", "text/css; charset=utf-8"),
    "/workflow.css": (UI / "workflow.css", "text/css; charset=utf-8"),
    **{f"/{name}.js": (UI / f"{name}.js", _JS) for name in _SCRIPTS},
    "/assets/cage.json": (UI / "assets/cage.json", _JSON),
    "/assets/atomic-view.webp": (UI / "assets/atomic-view.webp", "image/webp"),
    "/assets/favicon.svg": (REPOSITORY / "website/assets/favicon.svg", "image/svg+xml"),
    "/assets/3dmol.js": (REPOSITORY / "website/vendor/3Dmol-min.js", _JS),
    "/assets/plex-mono.woff2": (REPOSITORY / "docs/_static/fonts/IBMPlexMono-Regular.woff2", "font/woff2"),
}
# Keep classic scripts in dependency order. The optional components are loaded
# from the last bundle on the first visit to their respective tools.
BUNDLES = {
    "/bundles/engine.js": (
        "/assets/3dmol.js", "/assets/secondary.js", "/assets/instruments.js",
        "/mp4.js", "/structure-export.js", "/movie.js",
    ),
    "/bundles/workspace.js": (
        "/session-panel.js", "/job-receipts.js", "/report-reader.js", "/records.js",
        "/directories.js", "/generation-report.js", "/binder-settings.js",
        "/manual-edits.js", "/dynamic-viewer.js", "/workflow-pages.js", "/workflow.js",
        "/structure-model.js", "/structure-templates.js", "/structure-io.js", "/structure-lighting.js",
        "/structure-studio.js", "/structure-view.js", "/structure-canvas.js", "/structure-recovery.js",
        "/structure-editor.js", "/viewer.js", "/game.js",
    ),
    "/bundles/optional.js": ("/wet-lab-handoff.js", "/longevity-references.js"),
}
PERMISSIONS_POLICY = "camera=(), microphone=(), geolocation=(), payment=()"
CSP = (
    "default-src 'none'; script-src 'self'; worker-src 'self' blob:; style-src 'self' 'unsafe-inline'; "
    "img-src 'self' data: blob:; font-src 'self'; connect-src 'self'; media-src blob:; "
    "base-uri 'none'; form-action 'none'; frame-ancestors 'none'; frame-src http://127.0.0.1:*"
)


# The panel accepts a structure upload up to this size. The proxy uses the same bound.
PROXY_BODY_LIMIT = 128 * 1024 * 1024
_WORKFLOW_CLOSED = (
    b'<!DOCTYPE html><html lang="en"><meta charset="utf-8">'
    b"<title>Disease workflow</title><body><p>The disease workflow is not open.</p></body></html>"
)
_WORKFLOW_DROPPED = (
    b'<!DOCTYPE html><html lang="en"><meta charset="utf-8">'
    b"<title>Disease workflow</title><body><p>The disease workflow closed. Open it again.</p></body></html>"
)
_WORKFLOW_CHANGED = "This workflow has ended or changed. Reopen it to see the current page."


class RequestError(Exception):
    def __init__(self, status: HTTPStatus, message: str):
        super().__init__(message)
        self.status = status


def _validated_ai_message(message: object) -> str:
    if not isinstance(message, str) or not message.strip():
        raise RequestError(HTTPStatus.BAD_REQUEST, "Enter a message.")
    try:
        size = len(message.encode("utf-8"))
    except UnicodeError:
        raise RequestError(HTTPStatus.BAD_REQUEST, "Enter a valid text message.") from None
    if size > AI_MESSAGE_LIMIT:
        raise RequestError(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, "The message exceeds 12,000 UTF-8 bytes.")
    return message


def _settings_receipt(data: dict) -> dict[str, str | bool]:
    """Keep confirmation IDs out of both the settings store and provider requests."""
    if "requestId" not in data:
        return {}
    identifier = data.pop("requestId")
    if not isinstance(identifier, str) or not re.fullmatch(r"[0-9a-f]{8}-(?:[0-9a-f]{4}-){3}[0-9a-f]{12}", identifier):
        raise RequestError(HTTPStatus.BAD_REQUEST, "Invalid settings request.")
    return {"requestId": identifier}


def _saved_defaults() -> dict[str, str]:
    try:
        return load_model_choices(strict=True)
    except ValueError:
        raise RequestError(
            HTTPStatus.INTERNAL_SERVER_ERROR,
            "Could not read saved model defaults. Check the local preferences file and retry.",
        ) from None


def _preferred_models() -> list[dict]:
    saved = _saved_defaults()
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


class DisplayCache:
    """Per-launcher, byte-bounded LRU for derived viewer responses. Always reread the source first."""

    def __init__(self, limit: int = 224 * 1024 * 1024):
        self.limit = limit
        self.size = 0
        self.lock = Lock()
        self.entries: OrderedDict[bytes, bytes] = OrderedDict()
        self.pending: dict[bytes, Future[bytes]] = {}

    def response(self, raw: bytes) -> bytes:
        with self.lock:
            if raw in self.entries:
                self.entries.move_to_end(raw)
                return self.entries[raw]
            pending = self.pending.get(raw)
            if pending is None:
                pending = self.pending[raw] = Future()
                owner = True
            else:
                owner = False
        if not owner:
            return pending.result()
        try:
            text = raw.decode("utf-8-sig")
            display = secondary_structure_view(text)
            if "cif" in display:
                display["pdb"] = text
            data = json.dumps({"cif": text, **display}, separators=(",", ":")).encode()
            size = len(raw) + len(data)
            if size <= self.limit:
                with self.lock:
                    while self.size + size > self.limit:
                        key, old = self.entries.popitem(last=False)
                        self.size -= len(key) + len(old)
                    self.entries[raw] = data
                    self.size += size
            pending.set_result(data)
            return data
        except BaseException as error:
            pending.set_exception(error)
            raise
        finally:
            with self.lock:
                del self.pending[raw]


class GameServer(ThreadingHTTPServer):
    def __init__(self, port: int, modified_ckpt: Path | None = None, *,
                 phone_engine: PhoneCpuEngine | None = None, phone_session: str | None = None):
        if port in RESERVED_PORTS:
            raise ValueError("Ports 4174 and 4175 are reserved for another program.")
        if phone_session is not None and (phone_engine is None or not re.fullmatch("[0-9a-f]{64}", phone_session)):
            raise ValueError("Invalid phone engine session.")
        super().__init__((HOST, port), Handler)
        self.phone_engine = phone_engine
        self.phone_session = phone_session
        self.modified_ckpt = usable_checkpoint(modified_ckpt)
        self.host = f"{HOST}:{self.server_port}"
        self.origin = f"http://{self.host}"
        self.settings_lock = Lock()
        self.library = LibraryIndex()
        self.displays = DisplayCache()
        self.catalog_lock = Lock()
        self.catalog_response: tuple[dict, bytes] | None = None
        self.pdf_lock = Lock()
        self.ai_lock = Lock()
        self.revision_secret = secrets.token_bytes(32)
        self.start_lock = Lock()
        # Serialize lifecycle changes with binding a connection to a specific
        # instance. Long uploads and waiting for panel responses stay outside.
        self.workflow_lock = Lock()
        self.workflow: DiseaseWorkflow | AttachedWorkflow = DiseaseWorkflow()
        self.longevity_workflow = DiseaseWorkflow()

    def workflow_for(self, owner: str) -> DiseaseWorkflow | AttachedWorkflow:
        if owner == "disease":
            return self.workflow
        if owner == "longevity" and not isinstance(self.workflow, AttachedWorkflow):
            return self.longevity_workflow
        raise RequestError(HTTPStatus.BAD_REQUEST, "Unknown workflow.")

    def open_workflow(self, owner: str, transfer: str | None = None) -> dict:
        with self.workflow_lock:
            workflow = self.workflow_for(owner)
            # Only the explicit setup shortcut can move an unsubmitted draft.
            # An occupied destination always keeps its own session.
            if transfer is not None:
                source = self.workflow_for("disease" if owner == "longevity" else "longevity")
                if not transfer or transfer != source.status().get("session"):
                    raise RequestError(HTTPStatus.CONFLICT, _WORKFLOW_CHANGED)
                if not workflow.status()["running"]:
                    self.workflow, self.longevity_workflow = self.longevity_workflow, self.workflow
                    workflow = source
            opened = workflow.open()
            if session := workflow.status().get("session"):
                opened["session"] = session
            if not isinstance(workflow, AttachedWorkflow):
                opened["owner"] = owner
            return opened

    def stop_workflow(self, owner: str, session: str | None) -> dict:
        with self.workflow_lock:
            workflow = self.workflow_for(owner)
            if session != workflow.status().get("session"):
                raise RequestError(HTTPStatus.CONFLICT, _WORKFLOW_CHANGED)
            return workflow.stop()

    def library_response(self) -> bytes:
        catalog = self.library.refresh(REPOSITORY).catalog
        with self.catalog_lock:
            if self.catalog_response and self.catalog_response[0] is catalog:
                return self.catalog_response[1]
            body = json.dumps(catalog, separators=(",", ":")).encode()
            self.catalog_response = (catalog, body) if len(body) <= 16 * 1024 * 1024 else None
            return body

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
        with self.settings_lock, settings_write_lock():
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
        # Older clients send the provider map directly. New clients also
        # include the defaults they saw, only for the providers they edited.
        expected = None
        if data.keys() == {"changes", "expected"}:
            data, expected = data["changes"], data["expected"]
            if (
                not isinstance(data, dict)
                or not isinstance(expected, dict)
                or data.keys() != expected.keys()
                or not all(isinstance(value, str) and value.strip() for value in expected.values())
            ):
                raise RequestError(HTTPStatus.BAD_REQUEST, "Invalid settings request.")
        if not data or any(
            provider not in PROVIDERS or not isinstance(choice, str) or not choice.strip()
            for provider, choice in data.items()
        ):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Select a research model.")

        def validate(current: dict[str, str]) -> None:
            for provider, choice in data.items():
                offered = choice in dict(model_choices(provider))
                if expected is not None and (
                    not offered or panel_model(provider, current) not in (expected[provider], choice)
                ):
                    raise RequestError(
                        HTTPStatus.CONFLICT, "Model defaults changed. Check saved defaults before saving."
                    )
                if not offered:
                    raise RequestError(
                        HTTPStatus.BAD_REQUEST, "Select a default research model offered for this provider."
                    )

        with self.settings_lock:
            save_model_choices(data, validate=validate)
            return _preferred_models()

    def update_custom_models(self, data: dict) -> dict:
        with self.settings_lock, settings_write_lock():
            # Validate the preferences before changing the model catalog.
            saved = _saved_defaults()
            if data.keys() == {"remove"}:
                item = next((row for row in custom_llms.catalog() if row["id"] == data["remove"]), None)
                if not item:
                    raise RequestError(HTTPStatus.CONFLICT, "The custom model is no longer available.")
                provider, model = item["provider"], item["model"]
                if provider in PROVIDERS and (
                    saved.get(provider) == model
                    or any(slot.model == model for slot in load_key_slots().get(provider, ()))
                ):
                    raise RequestError(
                        HTTPStatus.CONFLICT, "Change the default and any assigned keys before removing this model."
                    )
                custom_llms.remove(item["id"])
            else:
                provider = data.get("provider")
                if (
                    not {"provider", "model"} <= data.keys() <= {"provider", "model", "label", "url", "secret"}
                    or not all(isinstance(value, str) for value in data.values())
                    or provider not in (*PROVIDERS, "custom")
                ):
                    raise RequestError(HTTPStatus.BAD_REQUEST, "Invalid custom model settings.")
                if provider in PROVIDERS and data["model"].strip() in dict(model_choices(provider)):
                    raise RequestError(HTTPStatus.CONFLICT, "This model is already listed.")
                custom_llms.register(**data)
            return {"customModels": custom_llms.catalog(), "providers": _preferred_models()}

    @staticmethod
    def _validate_model(provider: str, model: object, *, allow_any: bool = False) -> None:
        if not isinstance(model, str) or not ((allow_any and model == "") or is_offered_model(provider, model)):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Select a model offered for this provider.")


def _version(path: Path) -> tuple[int, ...]:
    info = path.stat()
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns


def _representation(data: bytes) -> tuple[bytes, str]:
    return data, '"' + hashlib.sha256(data).hexdigest() + '"'


_SECONDARY = _representation(SECONDARY_STRUCTURE_SCRIPT.encode())


def _script_tag(route: str) -> bytes:
    return f'<script src="{route.removeprefix("/")}" defer></script>'.encode()


@lru_cache(maxsize=len(STATIC))
def _asset(path: Path, _version: tuple[int, ...]) -> tuple[bytes, str]:
    """Cache only the allowlisted UI files. Session-specific edits happen after this read."""
    data = path.read_bytes()
    if path == STATIC["/"][0]:
        # Only combine complete sequences in dependency order. A launcher
        # still serving an earlier version can use the original script URLs.
        for route, scripts in BUNDLES.items():
            sequence = rb"\s+".join(re.escape(_script_tag(script)) for script in scripts)
            data = re.sub(sequence, _script_tag(route), data, count=1)
    return _representation(data)


@lru_cache(maxsize=len(BUNDLES))
def _bundle(files: tuple[tuple[Path | None, tuple[int, ...]], ...]) -> tuple[bytes, str]:
    # Explicit separators also end a trailing line comment. Read component
    # bytes straight into the bundle, so startup needn't retain two copies.
    return _representation(b"\n;\n".join(path.read_bytes() if path else _SECONDARY[0] for path, _ in files))


def _bundle_bytes(scripts: tuple[str, ...]) -> tuple[bytes, str]:
    paths = (None if script == "/assets/secondary.js" else STATIC[script][0] for script in scripts)
    return _bundle(tuple((path, _version(path) if path else ()) for path in paths))


@lru_cache(maxsize=1)
def _french_catalog(files: tuple[tuple[Path, tuple[int, ...]], ...]) -> tuple[bytes, str]:
    catalog = {}
    for path, _ in files:
        catalog.update(json.loads(path.read_bytes()))
    return _representation(json.dumps(catalog, ensure_ascii=False, separators=(",", ":")).encode())


def _catalog_bytes() -> tuple[bytes, str]:
    paths = (UI / "locales" / f"{section}.fr-CA.json" for section in LANGUAGE_CATALOGS)
    return _french_catalog(tuple((p, _version(p)) for p in paths))


def check_installation() -> None:
    """Check the desktop resources and loopback binding without opening a session."""
    for path, _ in STATIC.values():
        if not path.is_file() or not path.stat().st_size:
            raise FileNotFoundError(f"Missing or empty Game UI file: {path}")
    _catalog_bytes()
    _generation_model()
    with GameServer(0):
        pass


def _handoff_checksum(stream: BinaryIO, inventory: str, note: str) -> str:
    """Bind both response headers and all downloaded bytes without buffering the ZIP.

    v1 is SHA-256 of the two LF-terminated ASCII headers followed by the
    32-byte SHA-256 of each consecutive 4 MiB block. Web Crypto can verify
    this incrementally even when the download is larger than browser memory.
    """
    digest = hashlib.sha256(f"{inventory}\n{note}\n".encode("ascii"))
    while block := stream.read(4 * 1024 * 1024):
        digest.update(hashlib.sha256(block).digest())
    stream.seek(0)
    return "v1=" + digest.hexdigest()


class Handler(BaseHTTPRequestHandler):
    server: GameServer

    def do_GET(self) -> None:
        try:
            self._check_host()
            if (target := live_target(self.path)) is not None:
                self._proxy_workflow(target)
                return
            path, _, query = self.path.partition("?")
            # On-device browser installations include the same CPU controls as
            # the APK. Never serve these overrides from a desktop or Mirror.
            if self.server.phone_engine is not None and path in PHONE_PAGE:
                name, mime = PHONE_PAGE[path]
                page = REPOSITORY / "Cell" / "phone-ui" / name
                if page.is_file():
                    self._send(page.read_bytes(), mime)
                    return
            if path in STATIC:
                file_path, mime = STATIC[path]
                body, etag = _asset(file_path, _version(file_path))
                if path == "/":
                    if isinstance(self.server.workflow, AttachedWorkflow):
                        body = body.replace(b'<html lang="en">', b'<html lang="en" data-attached-workflow>', 1)
                    self._send(body, mime)
                else:
                    self._send(body, mime, etag=etag)
            elif path in BUNDLES:
                body, etag = _bundle_bytes(BUNDLES[path])
                self._send(body, _JS, etag=etag)
            elif path == "/assets/secondary.js":
                body, etag = _SECONDARY
                self._send(body, _JS, etag=etag)
            elif path == "/api/locale/fr-CA":
                body, etag = _catalog_bytes()
                self._send(body, _JSON, etag=etag)
            elif path == "/api/settings":
                self._settings()
            elif path == "/api/generation-report":
                from rfproteina.disease.generation_report_controls import ReportForm

                report = ReportForm.initial()
                self._json({"enabled": report.enabled, "rows": report.row_dicts()})
            elif path == "/api/ai/providers":
                self._ai_providers()
            elif path == "/api/ai/presets":
                self._json({"presets": [_public_preset(item) for item in _prepared_messages()]})
            elif path == "/api/library":
                self._send(self.server.library_response(), _JSON)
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
            elif path == "/api/start-status":
                self._start_status(query)
            elif path == "/api/phone-engine" and self.server.phone_engine is not None:
                self._json(self.server.phone_engine.status())
            elif path == "/api/phone-engine/tools" and self.server.phone_engine is not None:
                try:
                    self._json(self.server.phone_engine.installed_tools())
                except (ImportError, OSError, RuntimeError, ValueError):
                    raise RequestError(
                        HTTPStatus.SERVICE_UNAVAILABLE, "Could not check the installed phone tools."
                    ) from None
            elif path == "/api/machines":
                search = parse_qs(query).get("q", [""])[0]
                self._json(
                    {
                        "system": "Phone CPU" if self.server.phone_engine is not None else platform.system(),
                        "processors": os.cpu_count(),
                        "hosts": [] if self.server.phone_engine is not None else discover_remote_machines(search),
                    }
                )
            elif path == "/api/workflow":
                owners = parse_qs(query, keep_blank_values=True).get("owner", ["disease"])
                if len(owners) != 1:
                    raise RequestError(HTTPStatus.BAD_REQUEST, "Unknown workflow.")
                self._json(self.server.workflow_for(owners[0]).status())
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
            if (target := live_target(self.path)) is not None:
                if self.headers.get("Origin") != self.server.origin:
                    raise RequestError(HTTPStatus.FORBIDDEN, "This action is available from the local game UI.")
                self._proxy_workflow(target)
                return
            if self.path not in (
                "/api/keys", "/api/models", "/api/pdf", "/api/start", "/api/start-cancel",
                "/api/ai/message", "/api/ai/scrub-message",
                "/api/workflow", "/api/workflow/stop", "/api/machines/browse", "/api/directories",
                "/api/generation-report", "/api/custom-models", "/api/account-models",
                "/api/wet-lab-handoff/preview", "/api/wet-lab-handoff/preflight", "/api/wet-lab-handoff",
                "/api/phone-engine/test", "/api/structures/save",
            ):
                raise RequestError(HTTPStatus.NOT_FOUND, "Resource unavailable.")
            if self.headers.get("Origin") != self.server.origin or self.headers.get("X-Game-UI") != "1":
                raise RequestError(HTTPStatus.FORBIDDEN, "This action is available from the local game UI.")
            if self.path == "/api/structures/save":
                data = self._read_json(limit=SAVE_REQUEST_LIMIT)
                try:
                    name = save_edited_structure(REPOSITORY, data)
                except FileExistsError:
                    raise RequestError(HTTPStatus.CONFLICT, "That name already exists. Choose another name.") from None
                except ValueError as error:
                    raise RequestError(HTTPStatus.UNPROCESSABLE_ENTITY, str(error)) from None
                except OSError:
                    raise RequestError(
                        HTTPStatus.INTERNAL_SERVER_ERROR, "The edited structures folder is unavailable."
                    ) from None
                self._json({"name": name}, HTTPStatus.CREATED)
                return
            # A generation report can carry the same long target lists as the workflow form.
            data = self._read_json(limit=PROXY_BODY_LIMIT if self.path in {
                "/api/generation-report", "/api/wet-lab-handoff/preview", "/api/wet-lab-handoff/preflight",
                "/api/wet-lab-handoff",
            } else BODY_LIMIT)
            if self.path == "/api/pdf":
                self._export_pdf(data)
            elif self.path == "/api/generation-report":
                self._validate_generation_report(data)
            elif self.path == "/api/wet-lab-handoff/preview":
                self._wet_lab_handoff(data, preview=True)
            elif self.path == "/api/wet-lab-handoff/preflight":
                self._wet_lab_handoff(data, preview=False, preflight=True)
            elif self.path == "/api/wet-lab-handoff":
                self._wet_lab_handoff(data, preview=False)
            elif self.path == "/api/start":
                self._start(data)
            elif self.path == "/api/start-cancel":
                self._start_cancel(data)
            elif self.path == "/api/phone-engine/test":
                if self.server.phone_engine is None:
                    raise RequestError(HTTPStatus.NOT_FOUND, "Phone CPU engine unavailable.")
                residues = data.get("residues", 100)
                if set(data) - {"residues"} or type(residues) is not int or residues not in (100, 200):
                    raise RequestError(HTTPStatus.BAD_REQUEST, "Select a 100- or 200-residue monomer test.")
                self._json(self.server.phone_engine.start_test(residues=residues))
            elif self.path == "/api/ai/message":
                self._ai_message(data)
            elif self.path == "/api/ai/scrub-message":
                self._scrub_ai_message(data)
            elif self.path == "/api/keys":
                receipt = _settings_receipt(data)
                keys = self.server.update_key(data)
                if receipt and data["mode"] == "edit" and keys[data["provider"]]["revision"] == data["revision"]:
                    receipt["unchanged"] = True
                self._json({"keys": keys, **receipt})
            elif self.path == "/api/custom-models":
                receipt = _settings_receipt(data)
                self._json({**self.server.update_custom_models(data), **receipt})
            elif self.path == "/api/account-models":
                provider = data.get("provider")
                if data.keys() != {"provider"} or provider not in ("openai", "claude"):
                    raise RequestError(HTTPStatus.BAD_REQUEST, "Select OpenAI or Claude to list account models.")
                models, slots = self._ai_settings()
                try:
                    key = checked_key(provider, key_for_model(provider, panel_model(provider, models), key_slots=slots))
                except ValueError:
                    raise RequestError(
                        HTTPStatus.CONFLICT, "Set a valid API key for the selected provider in Power-Ups."
                    ) from None
                self._json({"models": custom_llms.discover(provider, key)})
            elif self.path == "/api/directories":
                try:
                    view = directory_view(data)
                except DirectoryError as error:
                    raise RequestError(HTTPStatus.BAD_REQUEST, str(error)) from None
                except (OSError, RuntimeError, ValueError):
                    raise RequestError(HTTPStatus.INTERNAL_SERVER_ERROR, "Could not read the directory.") from None
                self._json(view)
            elif self.path == "/api/machines/browse":
                if self.server.phone_engine is not None:
                    raise RequestError(HTTPStatus.FORBIDDEN, "This workspace runs on the phone.")
                try:
                    host = pick_remote_machine()
                except ValueError as error:
                    raise RequestError(HTTPStatus.BAD_REQUEST, str(error)) from None
                self._json({"host": host})
            elif self.path in ("/api/workflow", "/api/workflow/stop"):
                owner = data.get("owner", "disease")
                try:
                    if self.path == "/api/workflow":
                        self._json(self.server.open_workflow(owner, data.get("transfer")))
                    else:
                        self._json(self.server.stop_workflow(owner, data.get("session")))
                except WorkflowError as error:
                    raise RequestError(HTTPStatus.SERVICE_UNAVAILABLE, str(error)) from None
            else:
                self._json({"providers": self.server.update_models(data)})
        except RequestError as error:
            self._json({"error": str(error)}, error.status)
        except custom_llms.ModelError as error:
            self._json({"error": str(error)}, HTTPStatus.BAD_REQUEST)
        except SettingsBusyError:
            self._json(
                {"error": "Another window is saving settings. Try again shortly."}, HTTPStatus.SERVICE_UNAVAILABLE
            )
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
            try:
                custom = custom_llms.catalog()
            except (OSError, ValueError):
                custom = None
        self._json(
            {
                "providers": providers,
                "conditionalModelUpdates": True,
                "keySaveReceipts": True,
                "customModelReceipts": True,
                "keys": keys,
                "keyError": key_error,
                "checkpoint": _generation_model(),
                "customModels": custom,
            }
        )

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
        with suppress(OSError, ValueError):
            configured.extend(
                {"id": row["id"], "label": row["label"], "model": row["model"]}
                for row in custom_llms.catalog()
                if row["provider"] == "custom"
            )
        self._json({"providers": configured})

    def _ai_message(self, data: dict) -> None:
        provider, model = data.get("provider"), data.get("model")
        custom = isinstance(provider, str) and provider.startswith("custom-")
        required = {"provider", "model", "message"}
        if (
            data.keys() not in (required, required | {"preset"})
            or not isinstance(provider, str)
            or (provider not in PROVIDERS and not custom)
            or not isinstance(model, str)
            or (not custom and not is_offered_model(provider, model))
        ):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Select an AI provider and enter a message.")
        preset = _prepared_message(data["preset"]) if "preset" in data else None
        if "preset" in data and preset is None:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose an available prepared message.")
        message = _validated_ai_message(data["message"])
        system = AI_SYSTEM_MESSAGE
        if preset is not None:
            if any(field in message for field in preset["placeholders"]):
                raise RequestError(HTTPStatus.BAD_REQUEST, "Replace the bracketed fields before sending.")
            system = str(preset["system"])

        if custom:
            registered = any(
                row["provider"] == "custom" and row["id"] == provider and row["model"] == model
                for row in custom_llms.catalog()
            )
            if not registered:
                raise RequestError(HTTPStatus.CONFLICT, "The custom model is no longer available.")
            key = ""
        else:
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
            if custom:
                reply = complete_chat("custom", system, message, chat_models={"custom": provider})
            else:
                reply = complete_chat(
                    provider, system, message, api_keys={provider: key}, chat_models={provider: model}
                )
        except (OSError, ValueError):
            raise RequestError(
                HTTPStatus.BAD_GATEWAY, "The selected AI could not answer. Check its API key and model settings."
            ) from None
        finally:
            self.server.ai_lock.release()
        self._json({"provider": provider, "model": model, "reply": reply.replace(key, "[redacted]") if key else reply})

    def _scrub_ai_message(self, data: dict) -> None:
        label = data.get("label")
        if data.keys() != {"label", "message"} or not isinstance(label, str):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Enter a name and message to save.")
        label = label.strip()
        if not label or len(label) > AI_MESSAGE_LABEL_LIMIT or any(char in label for char in "\0\r\n"):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Enter a message name of 1 to 80 characters on one line.")
        message = _validated_ai_message(data["message"])
        label = scrub_for_upload(label)
        message = _validated_ai_message(scrub_for_upload(message))
        if len(label) > AI_MESSAGE_LABEL_LIMIT:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Shorten the message name to 80 characters.")
        self._json({"label": label, "message": message})

    def _run_folder(self, run_id: str) -> Path:
        folder = self.server.library.run_folder(run_id)
        if folder is None or folder.resolve(strict=True) != folder or not folder.is_dir():
            raise FileNotFoundError
        return folder

    def _validate_generation_report(self, data: dict) -> None:
        """Check the workflow's editable comparisons without saving or rendering a report."""
        from rfproteina.disease.generation_report_controls import BENCHMARK_FIELDS, ReportForm

        rows = data.get("rows")
        if data.keys() != {"rows"} or not isinstance(rows, list):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Supply a list of report benchmarks.")
        names = set(BENCHMARK_FIELDS)
        for index, row in enumerate(rows, 1):
            if not isinstance(row, dict) or row.keys() != names or not all(isinstance(v, str) for v in row.values()):
                raise RequestError(HTTPStatus.BAD_REQUEST, f"Benchmark {index}. Supply all six fields as text.")
        fields = {"report_editor": ["yes"], "generation_pdf": ["yes"]}
        for name in BENCHMARK_FIELDS:
            fields["benchmark_" + name] = [row[name] for row in rows]
        try:
            ReportForm().posted(fields).benchmarks()
        except ValueError as error:
            raise RequestError(HTTPStatus.BAD_REQUEST, str(error)) from None
        self._json({"valid": True})

    def _pdf_settings(self, data: dict) -> tuple[list[str], str, bool, bool, str]:
        ids, title = data.get("runs"), data.get("title", "")
        review, benchmarks = data.get("review", True), data.get("benchmarks", True)
        language = data.get("language", "en")
        if (
            not isinstance(ids, list)
            or not ids
            or not all(isinstance(item, str) for item in ids)
            or len(set(ids)) != len(ids)
            or not isinstance(title, str)
            or len(title) > 120
            or not isinstance(review, bool)
            or not isinstance(benchmarks, bool)
            or not isinstance(language, str)
            or language not in REPORT_LANGUAGES
        ):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Check the selected runs and report settings.")
        return ids, title.strip(), review, benchmarks, language

    def _export_pdf(self, data: dict) -> None:
        ids, title, review, benchmarks, language = self._pdf_settings(data)
        try:
            folders = [self._run_folder(run_id) for run_id in ids]
        except OSError as error:
            raise RequestError(HTTPStatus.NOT_FOUND, "Refresh the archive and select the runs again.") from error
        try:
            if __package__:
                from .report_export import render_saved_pdf
            else:
                from report_export import render_saved_pdf

            with self.server.pdf_lock:
                payload = render_saved_pdf(
                    folders, title=title.strip(), review_layout=review, benchmarks=benchmarks, language=language
                )
            if not payload.startswith(b"%PDF-") or not payload.rstrip().endswith(b"%%EOF"):
                raise ValueError
        except Exception as error:
            raise RequestError(
                HTTPStatus.UNPROCESSABLE_ENTITY, "The report maker could not read the selected runs or render the PDF."
            ) from error
        self._send(payload, "application/pdf")

    def _wet_lab_handoff(self, data: dict, *, preview: bool, preflight: bool = False) -> None:
        """Re-index opaque run IDs and bind the export to the reviewed archive bytes."""
        if __package__:
            from . import wet_lab_handoff as handoff
        else:
            import wet_lab_handoff as handoff

        ids, title, review_layout, benchmarks, language = self._pdf_settings(data)
        lookup = data.get("lookup_missing_references", False)
        if type(lookup) is not bool:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose whether to check public target references.")
        if preview:
            if data.keys() - {"runs", "lookup_missing_references"}:
                raise RequestError(HTTPStatus.BAD_REQUEST, "Choose saved runs to review handoff candidates.")
            revision, candidates = None, []
        else:
            revision, candidates = data.get("archive_revision"), data.get("candidates")
            coding_host = data.get("coding_host", "ecoli")
            coding_excluded_sites = data.get("coding_excluded_sites", [])
            if (
                not isinstance(revision, str) or not re.fullmatch(r"[0-9a-f]{64}", revision)
                or not isinstance(candidates, list) or not candidates
                or not all(isinstance(item, str) for item in candidates)
                or len(set(candidates)) != len(candidates)
                or ("brief" in data and not isinstance(data["brief"], dict))
                or not isinstance(coding_host, str) or coding_host not in {"ecoli", "yeast", "cho"}
                or data.keys() - ({
                    "runs", "candidates", "archive_revision", "lookup_missing_references", "coding_host",
                    "coding_excluded_sites",
                } if preflight else {
                    "runs", "candidates", "archive_revision", "title", "review", "benchmarks", "language", "brief",
                    "lookup_missing_references", "coding_host", "coding_excluded_sites",
                })
            ):
                raise RequestError(HTTPStatus.BAD_REQUEST, "Choose one or more available handoff candidates.")
            try:
                coding_excluded_sites = list(handoff.normalize_coding_excluded_sites(coding_excluded_sites))
            except handoff.InvalidSelectionError as error:
                raise RequestError(HTTPStatus.BAD_REQUEST, str(error)) from None
        try:
            snapshot = self.server.library.refresh(REPOSITORY)
            selected = {key: snapshot.runs[key].folder for key in ids}
        except (KeyError, OSError) as error:
            raise RequestError(HTTPStatus.NOT_FOUND, "Refresh the archive and select the runs again.") from error
        reviewed = None
        try:
            reviewed = handoff.review_runs(selected, revision=revision, lookup_missing_references=lookup)
            if preview:
                self._json(handoff.preview(reviewed))
                return
            if preflight:
                self._json(handoff.preflight_coding_inserts(
                    reviewed, candidates, coding_host=coding_host, coding_excluded_sites=coding_excluded_sites,
                ))
                return
            with tempfile.TemporaryDirectory(prefix="wet-lab-handoff-") as temporary:
                output = Path(temporary) / "Wet-Lab-Handoff.zip"
                with self.server.pdf_lock:
                    note = handoff.create_package(
                        reviewed, candidates, output, title=title, review_layout=review_layout,
                        benchmarks=benchmarks, language=language, brief=data.get("brief"), coding_host=coding_host,
                        coding_excluded_sites=coding_excluded_sites,
                    )
                    inventory = handoff.package_inventory(output)
                self._send_file(output, "application/zip", note=note, inventory=inventory)
        except handoff.ArchiveChangedError as error:
            raise RequestError(HTTPStatus.CONFLICT, str(error)) from None
        except (handoff.InvalidSelectionError, handoff.InvalidBriefError) as error:
            raise RequestError(HTTPStatus.BAD_REQUEST, str(error)) from None
        except DesignConstraintError:
            raise RequestError(
                HTTPStatus.UNPROCESSABLE_ENTITY,
                "No coding insert satisfies the excluded motifs and base-run limit. Change the motifs or construct.",
            ) from None
        except DesignSearchLimitError:
            raise RequestError(
                HTTPStatus.UNPROCESSABLE_ENTITY,
                "Codon search reached its state budget; a valid insert may still exist. Reduce the excluded motifs.",
            ) from None
        except Exception as error:
            if reviewed is not None:
                try:
                    reviewed.unchanged()
                except handoff.ArchiveChangedError as changed:
                    raise RequestError(HTTPStatus.CONFLICT, str(changed)) from None
            raise RequestError(
                HTTPStatus.UNPROCESSABLE_ENTITY, "The wet lab handoff could not be prepared from the selected runs."
            ) from error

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

    def _start_status(self, query: str) -> None:
        """Read one local child. This does not start a job and does not take the start lock."""
        origin = self.headers.get("Origin")
        if origin is not None and origin != self.server.origin:
            raise RequestError(HTTPStatus.FORBIDDEN, "This action is available from the local game UI.")
        jobs = parse_qs(query, max_num_fields=2).get("job", [])
        token = jobs[0] if len(jobs) == 1 else ""
        state = local_job_status(token) if _JOB_TOKEN.fullmatch(token or "") else None
        if state not in {"running", "finished", "failed"}:
            raise RequestError(
                HTTPStatus.NOT_FOUND,
                "That start is no longer on this page. Check the results before trying again.",
            )
        body = {"state": state}
        if state == "finished":
            body["sentence"] = "Finished."
        elif state == "failed":
            body["sentence"] = "The run stopped before it finished."
        self._json(body)

    def _start_cancel(self, data: dict) -> None:
        """Stop one local child. This does not start a job and does not take the start lock."""
        if set(data) - {"job"}:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose something this page can run.")
        token = data.get("job")
        state = stop_local(token) if isinstance(token, str) and _JOB_TOKEN.fullmatch(token) else None
        if state not in {"running", "finished", "failed"}:
            raise RequestError(
                HTTPStatus.NOT_FOUND,
                "That start is no longer on this page. Check the results before trying again.",
            )
        body = {"state": state}
        if state == "finished":
            body["sentence"] = "Finished."
        elif state == "failed":
            body["sentence"] = "The run stopped before it finished."
        self._json(body)

    def _start(self, data: dict) -> None:
        if set(data) - {"kind", "method", "runId", "checkpoint", "generations"}:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose something this page can run.")
        kind = data.get("kind")
        method = data.get("method", "")
        run_id = data.get("runId")
        checkpoint = data.get("checkpoint", "original")
        generations = data.get("generations", 1)
        known = {"proteina", "screen", "refold", "design", "results", "validation"}
        if kind not in known or not isinstance(method, str) or not isinstance(run_id, str):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose something this page can run.")
        if kind == "proteina" and method:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose something this page can run.")
        if kind != "proteina" and not method:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose something this page can run.")
        if "checkpoint" in data and kind not in {"proteina", "design"}:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose something this page can run.")
        if "generations" in data and kind != "proteina":
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose something this page can run.")
        if not isinstance(checkpoint, str) or checkpoint not in {"original", "modified"}:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Choose Original RFD4 or Modified Low Toxic.")
        if kind == "proteina" and (type(generations) is not int or generations < 1):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Generations per structure must be a positive whole number.")
        try:
            folder = self._run_folder(run_id)
        except (FileNotFoundError, OSError) as error:
            raise RequestError(HTTPStatus.NOT_FOUND, "Refresh the archive and select the run again.") from error
        if not self.server.start_lock.acquire(blocking=False):
            raise RequestError(HTTPStatus.CONFLICT, "A start is already running.")
        try:
            if kind == "proteina":
                receipt = start_proteina(
                    folder, model=checkpoint, modified_ckpt=self.server.modified_ckpt, generations=generations,
                )
            elif kind == "design":
                receipt = start_design(folder, method, model=checkpoint, modified_ckpt=self.server.modified_ckpt)
            elif kind == "screen":
                receipt = start_screen(folder, method)
            elif kind == "refold":
                receipt = start_refold(folder, method)
            elif kind == "results":
                receipt = start_results(folder, method)
            else:
                receipt = start_validation(folder, method)
        except ValueError as error:
            raise RequestError(HTTPStatus.BAD_REQUEST, str(error)) from error
        finally:
            self.server.start_lock.release()
        self._json(_public_start(receipt))

    def _reports(self, route: str) -> None:
        run_id, separator, document_id = route.partition("/")
        folder = self._run_folder(run_id)
        try:
            if not separator:
                self._json({"reports": list_reports(folder)})
                return
            if document_id.endswith("/table"):
                data, mime = read_report(folder, document_id.removesuffix("/table"), full_table=True)
            else:
                data, mime = read_report(folder, document_id)
            self._send(data, mime)
        except ValueError as error:
            raise RequestError(HTTPStatus.UNPROCESSABLE_ENTITY, "This report could not be displayed.") from error

    def _structure(self, identifier: str, *, display: bool = False) -> None:
        structure = self.server.library.structure(identifier)
        if structure is None:
            raise FileNotFoundError
        try:
            raw = structure.coordinates()
            if display:
                self._send(self.server.displays.response(raw), _JSON)
            else:
                self._send(raw, "text/plain; charset=utf-8")
        except (EOFError, zstandard.ZstdError) as error:
            raise RequestError(HTTPStatus.UNPROCESSABLE_ENTITY, "The structure could not be decoded.") from error

    def _proxy_workflow(self, target: str) -> None:
        """Forward a validated live target. The browser stays on this server's port."""
        session, target = panel_request(target)
        body = None
        if self.command == "POST":
            text = self.headers.get("Content-Length", "0").strip()
            if not text.isascii() or not text.isdecimal() or len(text) > 10 or int(text) > PROXY_BODY_LIMIT:
                self._send(
                    b"<!DOCTYPE html><html lang=\"en\"><meta charset=\"utf-8\"><title>Disease workflow</title>"
                    b"<body><p>That upload is too large.</p></body></html>",
                    "text/html; charset=utf-8",
                    HTTPStatus.REQUEST_ENTITY_TOO_LARGE,
                )
                return
            length = int(text)
            body = self.rfile.read(length) if length else b""
            if len(body) != length:
                self._send(_WORKFLOW_DROPPED, "text/html; charset=utf-8", HTTPStatus.BAD_REQUEST)
                return
        forwarded = {}
        viewer_asset = self.command == "GET" and target.partition("?")[0].rstrip("/") == "/viewer/3dmol.js"
        if viewer_asset:
            validator = self.headers.get("If-None-Match")
            if validator:
                forwarded["If-None-Match"] = validator
        if self.command == "GET" and target.startswith("/step/"):
            # A delayed page load or browser history entry must not roll back
            # shared state. The panel's explicit Back and Forward controls POST.
            forwarded["X-Cell-No-Rewind"] = "1"
        content_type = self.headers.get("Content-Type")
        if content_type:
            forwarded["Content-Type"] = content_type
        connection = None
        started = False
        try:
            # Recheck after reading the request. The original session can end
            # during an upload and a new one can even reuse its loopback port.
            with self.server.workflow_lock:
                workflow = self.server.workflow
                if session and session == self.server.longevity_workflow.status().get("session"):
                    workflow = self.server.longevity_workflow
                if session != workflow.status().get("session", ""):
                    self._send(_WORKFLOW_CHANGED.encode(), "text/plain; charset=utf-8", HTTPStatus.CONFLICT)
                    return
                upstream = workflow.upstream()
                if upstream is None:
                    self._send(_WORKFLOW_CLOSED, "text/html; charset=utf-8", HTTPStatus.SERVICE_UNAVAILABLE)
                    return
                if isinstance(upstream, str):
                    connection = http.client.HTTPConnection("localhost", timeout=5)
                    connection.sock = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
                    connection.sock.settimeout(5)
                    connection.sock.connect(upstream)
                    upstream = None
                else:
                    connection = http.client.HTTPConnection(*upstream, timeout=5)
                    connection.connect()
                connection.sock.settimeout(None)
            connection.request(self.command, target, body=body, headers=forwarded)
            upstream_reply = connection.getresponse()
            payload = upstream_reply.read()
            reply_type = upstream_reply.getheader("Content-Type", "")
            if reply_type.startswith("text/html"):
                payload = rewrite_panel_html(payload, session=session)
                # The setup form can change height by hundreds of pixels
                # under the embedded layout. Load its local style before the
                # frame's load event, while leaving standalone pages alone.
                if b'<form class="landing"' in payload and b"data-workflow-style" not in payload:
                    payload = payload.replace(
                        b"</head>", b'<link data-workflow-style rel="stylesheet" href="/workflow.css">\n</head>', 1
                    )
            self.send_response(upstream_reply.status)
            started = True
            location = upstream_reply.getheader("Location")
            if location:
                self.send_header("Location", rewrite_location(location, upstream, session=session))
            if reply_type:
                self.send_header("Content-Type", reply_type)
            disposition = upstream_reply.getheader("Content-Disposition")
            if disposition:
                self.send_header("Content-Disposition", disposition)
            etag = upstream_reply.getheader("ETag")
            if viewer_asset and etag and (
                upstream_reply.status == 304
                or (upstream_reply.status == 200 and reply_type.startswith("application/javascript"))
            ):
                self.send_header("Cache-Control", "private, no-cache")
                self.send_header("ETag", etag)
            else:
                self.send_header("Cache-Control", "no-store")
            if upstream_reply.status != 304:
                self.send_header("Content-Length", str(len(payload)))
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "same-origin")
            self.send_header("Permissions-Policy", PERMISSIONS_POLICY)
            self.send_header("Cross-Origin-Resource-Policy", "same-origin")
            self.send_header("X-Frame-Options", "SAMEORIGIN")
            self.end_headers()
            if payload:
                self.wfile.write(payload)
        except (OSError, http.client.HTTPException, TimeoutError, ValueError):
            if not started:
                with suppress(OSError):
                    self._send(_WORKFLOW_DROPPED, "text/html; charset=utf-8", HTTPStatus.BAD_GATEWAY)
        finally:
            if connection is not None:
                connection.close()

    def _check_host(self) -> None:
        if self.headers.get_all("Host") != [self.server.host]:
            raise RequestError(HTTPStatus.FORBIDDEN, "Open the loopback address printed by the launcher.")
        # Loopback is shared by applications. No cross-origin page, including
        # a second port on this phone, may use the workspace's credentials.
        if self.server.phone_engine is not None and (
            self.headers.get_all("Origin", []) not in ([], [self.server.origin])
            or self.headers.get_all("Sec-Fetch-Site", []) not in ([], ["none"], ["same-origin"])
            or self.headers.get("Transfer-Encoding") is not None
            or any(
                len(self.headers.get_all(k, [])) > 1 for k in ("Cookie", "Content-Length", "Content-Type", "X-Game-UI")
            )
        ):
            raise RequestError(HTTPStatus.FORBIDDEN, "Open this workspace from H.U.M.A.N.")
        if self.server.phone_session is not None:
            cookie_header = self.headers.get("Cookie", "")
            if sum(item.strip().startswith("HumanPhone=") for item in cookie_header.split(";")) != 1:
                raise RequestError(HTTPStatus.FORBIDDEN, "Open this workspace from H.U.M.A.N.")
            cookies = SimpleCookie()
            try:
                cookies.load(cookie_header)
            except CookieError:
                raise RequestError(HTTPStatus.FORBIDDEN, "Open this workspace from H.U.M.A.N.") from None
            session = cookies.get("HumanPhone")
            if not session or not session.value.isascii() or not hmac.compare_digest(
                session.value, self.server.phone_session
            ):
                raise RequestError(HTTPStatus.FORBIDDEN, "Open this workspace from H.U.M.A.N.")

    def _read_json(self, *, limit: int) -> dict:
        if self.headers.get_content_type() != "application/json":
            raise RequestError(HTTPStatus.UNSUPPORTED_MEDIA_TYPE, "Send JSON settings.")
        length = self.headers.get("Content-Length", "")
        if not length.isascii() or not length.isdecimal() or len(length) > len(str(limit)) or int(length) > limit:
            raise RequestError(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, "Invalid settings request length.")
        try:
            data = json.loads(self.rfile.read(int(length)))
        except (UnicodeError, ValueError, RecursionError) as error:
            raise RequestError(HTTPStatus.BAD_REQUEST, "Invalid settings request.") from error
        if not isinstance(data, dict):
            raise RequestError(HTTPStatus.BAD_REQUEST, "Invalid settings request.")
        return data

    def _json(self, value: object, status: HTTPStatus = HTTPStatus.OK) -> None:
        self._send(json.dumps(value, separators=(",", ":")).encode(), _JSON, status)

    def _response_headers(self, size: int, mime: str, status: HTTPStatus, *, etag: str = "",
                          note: str = "", inventory: str = "", checksum: str = "") -> None:
        self.send_response(status)
        self.send_header("X-Game-UI-Protocol", GAME_UI_PROTOCOL)
        self.send_header("X-Game-UI-Editor", "1")
        self.send_header("Content-Type", mime)
        if mime == "application/pdf":
            self.send_header("Content-Disposition", 'attachment; filename="generation-report.pdf"')
        elif mime == "application/zip":
            self.send_header("Content-Disposition", 'attachment; filename="Wet-Lab-Handoff.zip"')
            if note:
                self.send_header("X-Handoff-Note", note)
            if inventory:
                self.send_header("X-Handoff-Inventory", inventory)
                self.send_header("X-Handoff-Checksum", checksum)
        if status != HTTPStatus.NOT_MODIFIED:
            self.send_header("Content-Length", str(size))
        if etag:
            self.send_header("ETag", etag)
            self.send_header("Cache-Control", "private, no-cache")
        else:
            self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Security-Policy", CSP)
        self.send_header("Permissions-Policy", PERMISSIONS_POLICY)
        self.send_header("X-Frame-Options", "DENY")
        self.send_header("Cross-Origin-Resource-Policy", "same-origin")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.end_headers()

    def _send(self, data: bytes, mime: str, status: HTTPStatus = HTTPStatus.OK, *, etag: str = "") -> None:
        if etag and any(
            value.strip() in ("*", etag, "W/" + etag)
            for header in self.headers.get_all("If-None-Match", [])
            for value in header.split(",")
        ):
            status = HTTPStatus.NOT_MODIFIED
        self._response_headers(len(data), mime, status, etag=etag)
        if status == HTTPStatus.NOT_MODIFIED:
            return
        with suppress(BrokenPipeError, ConnectionResetError, ConnectionAbortedError):
            self.wfile.write(data)

    def _send_file(self, path: Path, mime: str, *, note: tuple[int, int, int] | None = None,
                   inventory: dict[str, int] | None = None) -> None:
        with path.open("rb") as stream:
            cover = ",".join(map(str, note)) if note else ""
            receipt = json.dumps(inventory, ensure_ascii=True, separators=(",", ":")) if inventory is not None else ""
            checksum = _handoff_checksum(stream, receipt, cover) if receipt else ""
            self._response_headers(os.fstat(stream.fileno()).st_size, mime, HTTPStatus.OK,
                                   note=cover, inventory=receipt, checksum=checksum)
            with suppress(BrokenPipeError, ConnectionResetError, ConnectionAbortedError):
                shutil.copyfileobj(stream, self.wfile, length=1024 * 1024)

    def log_message(self, _format: str, *_args) -> None:
        pass


def _open_browser(url: str) -> None:
    import webbrowser

    with suppress(webbrowser.Error, OSError):
        if webbrowser.open(url):
            return
    print(f"Open {url} in your browser to use the Game UI.", flush=True)


# Another program owns these loopback ports. Never bind them.
RESERVED_PORTS = frozenset({4174, 4175})


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--port",
        type=int,
        help="Loopback port for the game UI (default 4176). Ports 4174 and 4175 are reserved.",
    )
    parser.add_argument("--open-browser", action="store_true", help="Open the Game UI in the default browser")
    parser.add_argument(
        "--modified-ckpt",
        type=Path,
        default=None,
        help="Disease checkpoint file. When that file is present, Home can generate with Modified Low Toxic.",
    )
    args = parser.parse_args()
    port = 4176 if args.port is None else args.port
    if port in RESERVED_PORTS:
        parser.error("Ports 4174 and 4175 are reserved for another program. Choose another port.")
    modified = usable_checkpoint(args.modified_ckpt)
    if args.modified_ckpt is not None and modified is None:
        print(
            "Modified Low Toxic needs a checkpoint file, so Original RFD4 is the model this page can generate with.",
            flush=True,
        )
    try:
        server = GameServer(port, modified)
    except OSError as error:
        # A desktop launch should only open a socket that this process owns.
        if not args.open_browser or args.port is not None or error.errno != errno.EADDRINUSE:
            raise
        server = GameServer(0, modified)
    with server:
        print(f"PROJECT H.U.M.A.N game UI · {server.origin}/", flush=True)
        if args.open_browser:
            # Let the server answer even if the browser waits for the page to load.
            Thread(target=_open_browser, args=(server.origin + "/",), daemon=True).start()
        with suppress(KeyboardInterrupt):
            server.serve_forever()


if __name__ == "__main__":
    main()
