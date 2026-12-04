"""Verify the offline and concurrent behavior of the pinned public archive fixtures."""

import gzip
import hashlib
import io
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier

import pytest

from tests.helpers import hotspot_archive as archive


def test_concurrent_download_is_published_atomically_and_reused_offline(tmp_path, monkeypatch):
    entry = "7SOU"
    raw = b"data_7SOU\n"
    monkeypatch.setattr(archive, "_CACHE", tmp_path)
    monkeypatch.setitem(archive._SHA256, entry, hashlib.sha256(raw).hexdigest())
    ready = Barrier(2)

    def open_archive(url, timeout):
        assert url == "https://files.rcsb.org/download/7SOU.cif" and timeout > 0
        ready.wait(timeout=5)
        return io.BytesIO(raw)

    monkeypatch.setattr(archive, "urlopen", open_archive)
    with ThreadPoolExecutor(max_workers=2) as workers:
        assert list(workers.map(archive.archive_cif, (entry, entry))) == [raw, raw]
    cached = tmp_path / "7SOU.cif.gz"
    assert list(tmp_path.iterdir()) == [cached]
    assert gzip.decompress(cached.read_bytes()) == raw
    monkeypatch.setattr(archive, "urlopen", lambda *a, **k: pytest.fail("Expected offline cache reuse"))
    assert archive.archive_cif(entry) == raw
    cached.write_bytes(gzip.compress(b"different revision"))
    with pytest.raises(ValueError, match="cached.*SHA-256"):
        archive.archive_cif(entry)


def test_download_digest_mismatch_leaves_no_cache_entry(tmp_path, monkeypatch):
    monkeypatch.setattr(archive, "_CACHE", tmp_path)
    monkeypatch.setattr(archive, "urlopen", lambda *a, **k: io.BytesIO(b"changed archive"))
    with pytest.raises(ValueError, match="downloaded.*SHA-256"):
        archive.archive_cif("6YZC")
    assert not list(tmp_path.iterdir())
