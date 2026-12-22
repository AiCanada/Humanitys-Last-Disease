"""Put signed ARM64 binaries in Android's native library directory and weights in an asset split."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import struct
import tarfile
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path, PurePosixPath

from Cell.phone_package import MODEL_HASHES, source_archive, verify_package

ANDROID = "http://schemas.android.com/apk/res/android"
PACKAGE = "org.aicanada.human"
NATIVE = "lib/arm64-v8a/"
LAUNCHER = {
    "bin/proot": "libProot.so",
    "libexec/proot/loader": "libLoader.so",
    "lib/libtalloc.so.2.6.0": "libtalloc.so",
    "lib/libandroid-shmem.so": "libandroid-shmem.so",
}


def manifests(build: Path) -> None:
    ET.register_namespace("android", ANDROID)
    android = "{" + ANDROID + "}"
    manifest = ET.parse(Path(__file__).with_name("AndroidManifest.xml"))
    root = manifest.getroot()
    app = root.find("application")
    app.set(android + "extractNativeLibs", "true")
    app.set(android + "networkSecurityConfig", "@xml/phone_network_security")
    app.set(android + "usesCleartextTraffic", "false")
    # Standalone never opens a desktop connection.
    for permission in root.findall("uses-permission"):
        if permission.get(android + "name") == "android.permission.ACCESS_NETWORK_STATE":
            root.remove(permission)
    for name in ("FOREGROUND_SERVICE", "FOREGROUND_SERVICE_SPECIAL_USE"):
        root.insert(1, ET.Element("uses-permission", {android + "name": "android.permission." + name}))
    service = ET.SubElement(app, "service", {
        android + "name": PACKAGE + ".cell.PhoneEngineService", android + "exported": "false",
        android + "foregroundServiceType": "specialUse",
    })
    ET.SubElement(service, "property", {
        android + "name": "android.app.PROPERTY_SPECIAL_USE_FGS_SUBTYPE",
        android + "value": "Run user-initiated CPU computation on the phone and preserve work while switching apps",
    })
    manifest.write(build / "Embedded.xml", encoding="utf-8", xml_declaration=True)
    split = ET.Element("manifest", {"package": PACKAGE, "split": "humanmodel", android + "isFeatureSplit": "true"})
    ET.SubElement(split, "uses-sdk", {android + "minSdkVersion": "29", android + "targetSdkVersion": "35"})
    ET.SubElement(split, "application", {android + "hasCode": "false"})
    ET.ElementTree(split).write(build / "Model.xml", encoding="utf-8", xml_declaration=True)


def record(stream, kind: bytes, name: str, payload: bytes = b"", mode: int = 0o644) -> None:
    path = PurePosixPath(name)
    raw = name.encode("utf-8")
    if not name or path.is_absolute() or ".." in path.parts or path.as_posix() != name or len(raw) > 4096:
        raise ValueError("Invalid guest runtime path")
    stream.write(struct.pack(">cIII", kind, mode & 0o777, len(raw), len(payload)))
    stream.write(raw)
    stream.write(payload)


def add_environment(apk: zipfile.ZipFile, runtime: Path, output: Path) -> str:
    """All native code is signed by the package installer. Extract data and links separately."""
    count = 0
    with tarfile.open(runtime / "termux-proot-arm64.tar.gz") as native:
        for path, lib in LAUNCHER.items():
            apk.writestr(NATIVE + lib, native.extractfile(path).read(), compress_type=zipfile.ZIP_DEFLATED)
    with output.open("wb") as dest, gzip.GzipFile(filename="", fileobj=dest, mode="wb",
                                                  compresslevel=2, mtime=0) as stream:
        for archive, prefix in [("system-arm64.tar.gz", ""), ("venv.tar", "opt/")]:
            with tarfile.open(runtime / archive, mode="r|*") as source:
                for entry in source:
                    if "__pycache__" in PurePosixPath(entry.name).parts:
                        continue
                    name = prefix + entry.name
                    if entry.isdir():
                        record(stream, b"D", name)
                    elif entry.issym():
                        record(stream, b"L", name, entry.linkname.encode("utf-8"))
                    elif entry.isfile():
                        payload = source.extractfile(entry).read()
                        if payload.startswith(b"\x7fELF"):
                            # Android signs, installs and owns executable files.
                            lib = f"libHuman{count:04d}.so"
                            apk.writestr(NATIVE + lib, payload, compress_type=zipfile.ZIP_DEFLATED, compresslevel=2)
                            record(stream, b"L", name, ("/native/" + lib).encode("ascii"))
                            count += 1
                        else:
                            record(stream, b"F", name, payload, entry.mode)
                    else:
                        raise ValueError(f"Unsupported runtime archive entry {entry.name}")
        record(stream, b"F", "root/model-bundle/config.json", (runtime / "config.json").read_bytes())
        stream.write(b"E")
    print(f"Packaged {count} ARM64 libraries and programs", flush=True)
    with output.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def build(runtime: Path, build: Path) -> None:
    inputs = verify_package(runtime)
    source = build / "mobile-project.tar.gz"
    source_archive(source)
    data = build / "runtime.gz"
    with zipfile.ZipFile(build / "unsigned.apk", "a", allowZip64=False) as apk:
        digest = add_environment(apk, runtime, data)
        apk.write(data, "assets/human-runtime.gz", compress_type=zipfile.ZIP_STORED)
        with io.BytesIO() as project_data:
            with gzip.GzipFile(filename="", mode="wb", fileobj=project_data, compresslevel=3, mtime=0) as stream:
                with tarfile.open(source) as project:
                    for entry in project:
                        if not entry.isfile():
                            raise ValueError("Unexpected project asset.")
                        record(stream, b"F", "root/human-project/" + entry.name, project.extractfile(entry).read(), entry.mode)
                stream.write(b"E")
            payload = project_data.getvalue()
            project = hashlib.sha256(payload).hexdigest()
            apk.writestr("assets/human-project.gz", payload)
        # Executables are versioned with data even when their length is unchanged.
        revision = hashlib.sha256((digest + inputs["sha256"]["venv.tar"] +
                                   inputs["sha256"]["system-arm64.tar.gz"]).encode()).hexdigest()
        apk.writestr("assets/human-engine.txt", revision + "\n" + project + "\n" + MODEL_HASHES["model.safetensors"])
    with zipfile.ZipFile(build / "model-unsigned.apk", "a", allowZip64=False) as split:
        split.write(runtime / "model.safetensors", "assets/human-model.safetensors", compress_type=zipfile.ZIP_STORED)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path)
    parser.add_argument("--runtime", type=Path)
    args = parser.parse_args()
    if args.runtime:
        build(args.runtime, args.target)
    else:
        manifests(args.target)
