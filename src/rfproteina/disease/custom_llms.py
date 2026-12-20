"""Local model registrations and explicitly selected, OpenAI-compatible servers."""

from __future__ import annotations

import http.client
import ipaddress
import json
import re
import secrets
from contextlib import closing
from urllib.parse import urlencode, urlsplit

from rfproteina.disease.key_store import load_secret, save_secret


class ModelError(ValueError):
    """A settings error safe to display without endpoint or credential details."""


def _model_id(value: str) -> bool:
    return bool(
        re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_./@:+-]{0,255}", value)
        and "//" not in value
        and not value.lower().startswith(("sk-", "xai-", "nvapi-", "hf_", "ghp_", "github_pat_"))
    )


def _endpoint(url: str) -> str:
    """Accept a server root, API base, or full chat completions URL."""
    try:
        parts = urlsplit(url)
        host = parts.hostname or ""
        port = parts.port
    except ValueError:
        raise ModelError("Enter a valid API server URL.") from None
    if (
        not host
        or not url.isascii()
        or len(url) > 2048
        or port == 0
        or re.search(r"[\s\\?#@\x00-\x1f\x7f]", url)
        or not re.fullmatch(r"[a-zA-Z0-9.:-]+", host)
        or not re.fullmatch(r"[a-zA-Z0-9_./~-]*", parts.path)
        or ".." in parts.path
    ):
        raise ModelError("Enter a valid API server URL.")
    local = host == "localhost"
    try:
        address = ipaddress.ip_address(host)
    except ValueError:
        pass
    else:
        if address.is_link_local or address.is_multicast or address.is_unspecified:
            raise ModelError("Enter a valid API server URL.")
        local = address.is_loopback or address.is_private
    if parts.scheme != "https" and not (parts.scheme == "http" and local):
        raise ModelError("Use HTTPS for hosted servers or HTTP for localhost and private IP addresses.")
    path = parts.path.rstrip("/") or "/v1"
    if not path.endswith("/chat/completions"):
        path += "/chat/completions"
    return parts._replace(path=path).geturl()


def _entries() -> list[dict[str, str]]:
    rows = load_secret("custom_llms").get("models", [])
    fields = {"id", "provider", "model", "label", "url", "secret"}
    if not isinstance(rows, list) or any(
        not isinstance(row, dict) or row.keys() != fields or not all(isinstance(v, str) for v in row.values())
        for row in rows
    ):
        raise ValueError("Custom model settings could not be read.")
    return rows


def catalog() -> list[dict]:
    """Return display metadata only. A damaged store must never be overwritten."""
    return [
        {key: row[key] for key in ("id", "provider", "model", "label", "url")} | {"hasKey": bool(row["secret"])}
        for row in _entries()
    ]


def choices(provider: str) -> tuple[tuple[str, str], ...]:
    try:
        rows = _entries()
    except (OSError, ValueError):
        return ()
    return tuple(
        (row["id"] if provider == "custom" else row["model"], row["label"])
        for row in rows
        if row["provider"] == provider
    )


def register(provider: str, model: str, label: str = "", url: str = "", secret: str = "") -> None:
    model, label, url, secret = model.strip(), label.strip(), url.strip(), secret.strip()
    if not _model_id(model):
        raise ModelError("Enter a model ID, without spaces, a URL or an API key.")
    if provider == "custom":
        url = _endpoint(url)
        if len(label) > 80 or not label.isprintable():
            raise ModelError("Enter a model name of up to 80 characters.")
        if secret and (secret in (label, model) or (len(secret) >= 8 and secret in label + model + url)):
            raise ModelError("Enter the API key only in the server API key field.")
        if secret and (not re.fullmatch(r"[!-~]{1,8192}", secret) or not secret.strip("*")):
            raise ModelError("Enter an API key value.")
    elif url or secret or label:
        raise ModelError("Use the provider card to assign the API key.")
    rows = _entries()
    if any((item["provider"], item["model"], item["url"]) == (provider, model, url) for item in rows):
        raise ModelError("This model is already listed.")
    rows.append(
        {
            "id": "custom-" + secrets.token_hex(12),
            "provider": provider,
            "model": model,
            "label": label or model,
            "url": url,
            "secret": secret,
        }
    )
    save_secret("custom_llms", {"models": rows})


def remove(identifier: str) -> None:
    rows = _entries()
    kept = [row for row in rows if row["id"] != identifier]
    if len(kept) == len(rows):
        raise ModelError("The custom model is no longer available.")
    save_secret("custom_llms", {"models": kept} if kept else {})


def _json(url: str, headers: dict[str, str], body: dict | None = None, *, timeout: float = 30) -> dict:
    # A direct connection never follows redirects with the user's credentials.
    parts = urlsplit(url)
    connection = http.client.HTTPSConnection if parts.scheme == "https" else http.client.HTTPConnection
    path = parts.path + ("?" + parts.query if parts.query else "")
    payload = json.dumps(body).encode() if body is not None else None
    try:
        with closing(connection(parts.hostname, parts.port, timeout=timeout)) as client:
            client.request("POST" if payload else "GET", path, payload, headers)
            response = client.getresponse()
            if response.status != 200:
                raise ValueError
            limit = 8 * 1024 * 1024
            data = response.read(limit + 1)
            if len(data) > limit:
                raise ValueError
            result = json.loads(data)
            if not isinstance(result, dict):
                raise ValueError
            return result
    except (OSError, ValueError, http.client.HTTPException, RecursionError):
        raise ModelError("The model server could not complete the request.") from None


def complete(identifier: str, system: str, message: str, *, timeout: float) -> str:
    row = next((item for item in _entries() if item["provider"] == "custom" and item["id"] == identifier), None)
    if not row:
        raise ModelError("The custom model is no longer available.")
    headers = {"Content-Type": "application/json", "Accept": "application/json"}
    key = row["secret"]
    if key:
        headers["Authorization"] = "Bearer " + key
    response = _json(
        _endpoint(row["url"]),
        headers,
        {
            "model": row["model"],
            "messages": [{"role": "system", "content": system}, {"role": "user", "content": message}],
        },
        timeout=timeout,
    )
    try:
        reply = response["choices"][0]["message"]["content"]
    except (KeyError, IndexError, TypeError):
        reply = None
    if not isinstance(reply, str) or not reply.strip():
        raise ModelError("The model server returned no chat message.")
    return reply.replace(key, "[redacted]") if key else reply


def discover(provider: str, key: str) -> list[str]:
    """List IDs for the selected account, without changing its defaults."""
    if provider == "openai":
        url = "https://api.openai.com/v1/models"
        headers = {"Authorization": "Bearer " + key}
    elif provider == "claude":
        url = "https://api.anthropic.com/v1/models"
        headers = {"x-api-key": key, "anthropic-version": "2023-06-01"}
    else:
        raise ModelError("Select OpenAI or Claude to list account models.")
    ids = set()
    pages = set()
    query = ""
    while True:
        page = _json(url + query, headers)
        items = page.get("data")
        if not isinstance(items, list):
            raise ModelError("The provider returned an invalid model list.")
        for item in items:
            model = item.get("id") if isinstance(item, dict) else None
            if isinstance(model, str) and _model_id(model) and key not in model:
                ids.add(model)
        if provider != "claude" or not page.get("has_more"):
            return sorted(ids)
        cursor = page.get("last_id")
        if not isinstance(cursor, str) or not cursor or cursor in pages:
            raise ModelError("The provider returned an invalid model list.")
        pages.add(cursor)
        query = "?" + urlencode({"after_id": cursor})
