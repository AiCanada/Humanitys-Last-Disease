"""Build a local phone runtime package without copying a desktop profile or run history.

Run as python -m Cell.phone_package from the project root. The system, virtual
environment and model files stay outside the repository's tracked sources.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import shutil
import subprocess
import tarfile
import tempfile
from pathlib import Path

from Cell.android.build_assets import build as build_assets
from Cell.phone_cpu_engine import MODEL_HASHES, RELEASE, REVISION

ROOT = Path(__file__).resolve().parent.parent
PROJECT_INPUTS = (
    ".project-root", "pyproject.toml", "README.md", "LICENSE", "src", "configs", "data",
    "game-ui", "website/assets", "website/vendor", "docs/_static/fonts", "scripts",
    "skills/rfd4-proteina-setup/scripts",
)
FORMAT = 1
RUNTIME_FILES = ("system-arm64.tar.gz", "termux-proot-arm64.tar.gz", "venv.tar")
FILES = (*RUNTIME_FILES, *MODEL_HASHES, "source.tar.gz", "HUMAN.apk")
BLOCKED = {"master.key", "api_keys.json", ".git", "outputs", "runs", "__pycache__", ".venv"}


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def phone_page() -> dict[str, bytes]:
    """Use the same UI resources in the phone's local browser and installed APK."""
    with tempfile.TemporaryDirectory() as tmp:
        assets = Path(tmp)
        build_assets(assets)
        routes = json.loads((assets / "routes.json").read_bytes())
        files = {name: (assets / routes[route][0]).read_bytes() for name, route in (
            ("index.html", "/"), ("phone.css", "/phone.css"), ("phone-cpu.js", "/phone-cpu.js")
        )}
    page = files["index.html"]
    if page.count(b'href="/cell-connection"') != 1:
        raise ValueError("The phone connection control is missing.")
    files["index.html"] = page.replace(b'href="/cell-connection"', b'href="#machines"')
    return files


def project_sources() -> dict[str, bool]:
    rows = subprocess.check_output(
        ["git", "ls-files", "-z", "--stage", "--", *PROJECT_INPUTS], cwd=ROOT
    ).decode("utf-8").split("\0")
    entries = {"Cell/phone_cpu_engine.py": False}
    for line in filter(None, rows):
        attrs, name = line.split("\t", 1)
        mode, _, stage = attrs.split()
        f = ROOT / name
        if (mode not in ("100644", "100755") or stage != "0" or f.is_symlink()
                or not f.is_file() or not f.resolve().is_relative_to(ROOT)
                or set(f.relative_to(ROOT).parts) & BLOCKED or f.name.startswith(".env")):
            raise ValueError(f"Unexpected deployment source {name}")
        entries[name] = mode == "100755" or name.endswith(".sh")
    return entries


def source_archive(destination: Path) -> None:
    def add(name: str, data: bytes, executable: bool = False) -> None:
        info = tarfile.TarInfo(name)
        info.mode = 0o755 if executable else 0o644
        info.size = len(data)
        archive.addfile(info, io.BytesIO(data))

    with tarfile.open(destination, "x:gz") as archive:
        for name, executable in sorted(project_sources().items()):
            path = ROOT / name
            content = path.read_bytes()
            if path.suffix in {".py", ".sh", ".js", ".html", ".css", ".md", ".toml", ".yaml", ".yml", ".json", ".mjs"}:
                content = content.replace(b"\r\n", b"\n")
            add(name, content, executable)
        for name, data in phone_page().items():
            add(f"Cell/phone-ui/{name}", data)


def verify_package(folder: Path) -> dict:
    manifest = json.loads((folder / "package.json").read_text(encoding="utf-8"))
    if (manifest.get("format") != FORMAT or manifest.get("architecture") != "aarch64"
            or manifest.get("model_repository") != RELEASE or manifest.get("model_revision") != REVISION
            or set(manifest.get("sha256", {})) != set(FILES)):
        raise ValueError("Unsupported or incomplete phone runtime.")
    for name in FILES:
        path = folder / name
        if not path.is_file() or path.is_symlink() or not path.stat().st_size:
            raise ValueError(f"Missing phone runtime component {name}")
        actual = digest(path)
        if actual != manifest["sha256"][name] or actual != MODEL_HASHES.get(name, actual):
            raise ValueError(f"Check the original phone package. Checksum mismatch for {name}")
    return manifest


def assemble(runtime: Path, model: Path, apk: Path, output: Path) -> None:
    output.mkdir(parents=True, exist_ok=False)
    source_archive(output / "source.tar.gz")
    sources = {**{name: runtime / name for name in RUNTIME_FILES},
               **{name: model / name for name in MODEL_HASHES}, "HUMAN.apk": apk}
    for name, path in sources.items():
        shutil.copyfile(path, output / name)
    manifest = {
        "format": FORMAT, "architecture": "aarch64",
        "source_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "model_repository": RELEASE, "model_revision": REVISION,
        "sha256": {name: digest(output / name) for name in FILES},
    }
    (output / "package.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    verify_package(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runtime", type=Path, required=True, help="Clean Linux ARM64 system and Python runtime")
    parser.add_argument("--model", type=Path, required=True, help="Pinned local model directory")
    parser.add_argument("--apk", type=Path, required=True, help="Signed Android -OnDevice build")
    parser.add_argument("--out", type=Path, required=True, help="Fresh local output directory")
    args = parser.parse_args()
    assemble(args.runtime, args.model, args.apk, args.out)
    print("Verified all phone package components.")
