"""Retrieve exact public mmCIF revisions for hotspot tests with an ignored local cache."""

import gzip
import hashlib
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

_CACHE = Path(os.environ.get(
    "RFPROTEINA_HOTSPOT_FIXTURE_CACHE", Path(__file__).resolve().parents[2] / "outputs" / "hotspot-reference-cif-cache",
))
_SHA256 = {
    "6YZC": "60c1aac5c055938eded0f8cf695c653403f46ad7867a540133201da3d16e46eb",
    "7GY4": "646ce46e4e7b8e4aa21b7c0c1399a5271fb6c42ce5d6670b0037df26eefee1a9",
    "7GY5": "19b26a6da9981dea8b69de7c41920c24102bb3dcc3dc81d547a328f8f40ebeee",
    "7SOU": "b12ad77319ce6afdc0bd4493d8b050fd79bee5a3e326053305c09192ed5373c4",
}
_MAX_BYTES = 1 << 20  # Each pinned, uncompressed file is under 1 MiB.


def archive_cif(entry: str) -> bytes:
    """Return verified mmCIF bytes, failing if the archive or an existing cache differs."""
    expected = _SHA256[entry]
    cache = _CACHE / f"{entry}.cif.gz"
    try:
        with gzip.open(cache, "rb") as stream:
            raw = stream.read(_MAX_BYTES + 1)
    except FileNotFoundError:
        cached = False
        with urlopen(f"https://files.rcsb.org/download/{entry}.cif", timeout=30) as response:
            raw = response.read(_MAX_BYTES + 1)
    else:
        cached = True
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError(f"The {'cached' if cached else 'downloaded'} {entry} CIF differs from its pinned SHA-256.")
    if not cached:
        _CACHE.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=_CACHE) as staging:
            temp = Path(staging) / cache.name
            temp.write_bytes(gzip.compress(raw, mtime=0))
            try:
                temp.replace(cache)
            except PermissionError:
                # Windows may deny replacement while another worker is reading
                # its already-published copy. Accept only identical bytes.
                if not cache.is_file():
                    raise
                with gzip.open(cache, "rb") as stream:
                    if stream.read(_MAX_BYTES + 1) != raw:
                        raise
    return raw
