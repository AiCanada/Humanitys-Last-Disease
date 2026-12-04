"""Only transient public-source GETs receive a bounded second attempt."""

import io
import socket
from contextlib import contextmanager
from urllib.error import HTTPError, URLError

import pytest

from rfproteina.disease import hotspot_sources as sources


@pytest.mark.parametrize(("error", "retries"), [
    (TimeoutError(), True),
    (URLError(ConnectionResetError()), True),
    (HTTPError("https://example.org", 429, "throttled", {"Retry-After": "2"}, None), True),
    (HTTPError("https://example.org", 503, "maintenance", {"Retry-After": "90"}, None), False),
    (HTTPError("https://example.org", 503, "maintenance", {"Retry-After": "invalid"}, None), False),
    (HTTPError("https://example.org", 404, "missing", {}, None), False),
    (URLError("invalid certificate"), False),
])
def test_bounded_retry_respects_status_and_provider_delay(monkeypatch, error, retries):
    responses = iter([error, io.BytesIO(b"result")])
    delays = []
    monkeypatch.setattr(sources.time, "sleep", delays.append)

    def read(*args, **kwargs):
        item = next(responses)
        if isinstance(item, BaseException):
            raise item
        return item

    monkeypatch.setattr(sources, "urlopen", read)
    if retries:
        assert sources._get("https://example.org", "application/json") == b"result"
        assert delays == ([2.0] if isinstance(error, HTTPError) else [1.0])
    else:
        with pytest.raises(type(error)):
            sources._get("https://example.org", "application/json")
        assert not delays


def test_repeated_failure_is_bounded_and_http_date_is_respected(monkeypatch):
    attempts = []
    monkeypatch.setattr(sources.time, "sleep", lambda _: None)
    monkeypatch.setattr(sources.time, "time", lambda: 1)
    assert sources._retry_delay("Thu, 01 Jan 1970 00:00:04 GMT") == 3

    def read(*args, **kwargs):
        attempts.append(1)
        raise TimeoutError()

    monkeypatch.setattr(sources, "urlopen", read)
    with pytest.raises(TimeoutError):
        sources._get("https://example.org", "application/xml")
    assert len(attempts) == 2


@pytest.mark.parametrize("cause", [
    URLError(socket.gaierror(socket.EAI_AGAIN, "temporary DNS failure")),
    socket.gaierror(socket.EAI_AGAIN, "temporary DNS failure"),
    URLError(ConnectionResetError()),
    TimeoutError(),
])
@pytest.mark.parametrize("endpoint", ["efetch", "esearch"])
def test_temporary_transport_failure_retries_the_same_ncbi_query_and_rate_limit(monkeypatch, cause, endpoint):
    canonical = sources._eutils(endpoint, id="15694338", retmode="xml")
    retry = canonical.replace(sources.PUBMED, sources._NCBI_WEB_EUTILS, 1)
    requests, limits = [], []

    @contextmanager
    def slot(url):
        limits.append(url)
        yield

    def urlopen(request, timeout):
        requests.append(request.full_url)
        if len(requests) == 1:
            raise cause
        return io.BytesIO(b"official response")

    monkeypatch.setattr(sources, "slot", slot)
    monkeypatch.setattr(sources.time, "sleep", lambda _: None)
    monkeypatch.setattr(sources, "urlopen", urlopen)
    assert sources._get(canonical, "application/xml") == b"official response"
    assert requests == [canonical, retry] and limits == [canonical, canonical]


@pytest.mark.parametrize("first", [
    URLError(socket.gaierror(socket.EAI_NONAME, "unknown hostname")),
    HTTPError("https://example.org", 404, "missing", {}, None), b"", b"<broken",
    b"<PubmedArticleSet/>",
    b"<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>123</PMID><Article>"
    b"<ArticleTitle>Study</ArticleTitle><PublicationTypeList><PublicationType UI='D016441'>"
    b"Retracted Publication</PublicationType></PublicationTypeList></Article></MedlineCitation>"
    b"</PubmedArticle></PubmedArticleSet>",
])
def test_server_replies_and_permanent_dns_failure_do_not_consult_an_alternate_record(monkeypatch, first):
    calls = []

    def urlopen(request, timeout):
        calls.append(request.full_url)
        if isinstance(first, Exception):
            raise first
        return io.BytesIO(first)

    monkeypatch.setattr(sources, "urlopen", urlopen)
    records, problems = sources._fetch_batches(["123"], sources._get, inspect_text=True)
    assert len(calls) == 1
    if records:
        assert records[0].notices[0].kind == "retracted"
    else:
        assert problems


@pytest.mark.parametrize(("failure", "detail"), [
    (URLError(socket.gaierror(socket.EAI_AGAIN, "private resolver")), "temporary DNS failure"),
    (URLError(socket.gaierror(socket.EAI_NONAME, "private resolver")), "DNS resolution failed"),
    (TimeoutError("private transport"), "request timed out"),
    (HTTPError("https://example.org", 503, "private proxy", {}, None), "HTTP 503"),
    (ValueError("private response"), "invalid or unreadable PubMed response"),
])
def test_fetch_reports_cause_without_leaking_provider_error_text_or_reissuing_a_singleton(failure, detail):
    calls = []
    def read(url, accept):
        calls.append(url)
        raise failure
    papers, issues = sources._fetch_batches(["29449928"], read, inspect_text=True)
    assert len(calls) == 1 and not papers
    assert issues == (f"PubMed publication records unavailable for PMID 29449928 ({detail})",)
