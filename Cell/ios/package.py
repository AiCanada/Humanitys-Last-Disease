"""Build an importable UTM SE machine with no dependency on a host disk or API."""

from __future__ import annotations

import argparse
import hashlib
import json
import plistlib
import secrets
import shutil
import struct
import tempfile
import uuid
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
DISK = "HUMAN.qcow2"


def configuration(memory_mib: int = 3072) -> dict:
    """UTM QEMU configuration version 4. No shared folders or inbound port forwards."""
    if not 2048 <= memory_mib <= 8192:
        raise ValueError("Use 2048 through 8192 MiB for guest memory.")
    return {
        "Backend": "QEMU", "ConfigurationVersion": 4,
        "Information": {
            "Name": "H.U.M.A.N", "IconCustom": True, "Icon": "Human.png",
            "UUID": str(uuid.uuid4()).upper(),
            "Notes": "Experimental local ARM64 workspace. Open the desktop separately in H.U.M.A.N Mirror.",
        },
        "System": {
            "Architecture": "aarch64", "Target": "virt", "CPU": "max",
            "CPUFlagsAdd": [], "CPUFlagsRemove": [], "CPUCount": 2,
            "ForceMulticore": False, "MemorySize": memory_mib, "JITCacheSize": 0,
        },
        "QEMU": {
            "AdditionalArguments": [], "DebugLog": False, "UEFIBoot": True,
            "RNGDevice": True, "BalloonDevice": False, "TPMDevice": False,
            "Hypervisor": False, "RTCLocalTime": False, "PS2Controller": False, "MemoryLock": False,
        },
        "Input": {"UsbBusSupport": "3.0", "UsbSharing": False, "MaximumUsbShare": 0},
        "Sharing": {"DirectoryShareMode": "None", "DirectoryShareReadOnly": True, "ClipboardSharing": False},
        "Display": [{
            "Hardware": "virtio-gpu-pci", "DynamicResolution": False, "NativeResolution": False,
            "UpscalingFilter": "Linear", "DownscalingFilter": "Linear",
        }],
        "Drive": [{
            "ImageName": DISK, "ImageType": "Disk", "Interface": "VirtIO",
            "InterfaceVersion": 1, "Identifier": str(uuid.uuid4()).upper(), "ReadOnly": False,
        }],
        "Network": [{
            "Mode": "Emulated", "Hardware": "virtio-net-pci",
            "MacAddress": "02:" + secrets.token_bytes(5).hex(":"),
            "IsolateFromHost": False, "PortForward": [],
        }],
        "Serial": [], "Sound": [],
    }


def validate_disk(disk: Path) -> None:
    """Reject a development overlay that would lose its base after transfer."""
    with disk.open("rb") as stream:
        header = stream.read(104)
    if len(header) < 104 or header[:4] != b"QFI\xfb":
        raise ValueError("Expected a qcow2 disk.")
    version, offset, size = struct.unpack_from(">IQI", header, 4)
    if version not in (2, 3) or offset or size:
        raise ValueError("Flatten the backing image before packaging.")
    # qcow2 version 3 incompatible features include corruption and external data.
    if version == 3 and struct.unpack_from(">Q", header, 72)[0] & 0b111:
        raise ValueError("Use a clean, self-contained disk.")


def package(disk: Path, output: Path, memory_mib: int) -> Path:
    validate_disk(disk)
    config = configuration(memory_mib)
    output.mkdir(parents=True, exist_ok=False)
    target = output / "H.U.M.A.N.utm.zip"
    with tempfile.TemporaryDirectory(dir=output) as scratch:
        archive = Path(scratch) / target.name
        with zipfile.ZipFile(archive, "x", allowZip64=True) as package_file:
            package_file.writestr("H.U.M.A.N.utm/config.plist", plistlib.dumps(config))
            package_file.write(HERE / "Human.png", "H.U.M.A.N.utm/Data/Human.png")
            # The guest disk is already compressed. Avoid decompressing it to
            # re-compress it when the device unpacks the ZIP.
            package_file.write(disk, "H.U.M.A.N.utm/Data/" + DISK)
        with zipfile.ZipFile(archive) as check:
            if check.testzip() or plistlib.loads(check.read("H.U.M.A.N.utm/config.plist")) != config:
                raise ValueError("UTM archive verification failed.")
        shutil.move(archive, target)
    with target.open("rb") as file:
        checksum = hashlib.file_digest(file, "sha256").hexdigest()
    (output / (target.name + ".sha256")).write_text(checksum + "  " + target.name + "\n", encoding="ascii")
    print(json.dumps({"file": target.name, "bytes": target.stat().st_size, "sha256": checksum}))
    return target


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("disk", type=Path, help="A flattened, cleanly shut down ARM64 UTM disk")
    parser.add_argument("output", type=Path, help="Fresh local output folder")
    parser.add_argument("--memory-mib", type=int, default=3072)
    options = parser.parse_args()
    package(options.disk, options.output, options.memory_mib)
