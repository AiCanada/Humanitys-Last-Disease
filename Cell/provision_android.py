"""Install a trusted, locally assembled H.U.M.A.N ARM64 package on one Android device."""

from __future__ import annotations

import argparse
import json
import re
import subprocess
from datetime import datetime
from pathlib import Path

from Cell.phone_package import ROOT, verify_package
from Cell.start_phone_cpu import find_adb, start


def select_device(output: str, requested: str | None) -> str:
    online = [parts[0] for line in output.splitlines()
              if len(parts := line.split()) == 2 and parts[1] == "device"]
    if requested is None:
        if len(online) != 1:
            raise RuntimeError("Select one authorized Android phone with --device.")
        requested = online[0]
    if requested not in online or requested.startswith("-"):
        raise RuntimeError("The selected device is unavailable or has not authorized ADB.")
    return requested


def provision(folder: Path, adb_path: str | None, device: str | None, records: Path) -> Path:
    adb = find_adb(adb_path, {})
    manifest = verify_package(folder)
    devices = subprocess.check_output([adb, "devices"], text=True, timeout=15)
    serial = select_device(devices, device)

    def run(*args: str, timeout: int = 60) -> str:
        process = subprocess.run([adb, "-s", serial, *args], text=True, capture_output=True, timeout=timeout)
        if process.returncode:
            raise RuntimeError(f"Android {args[0]} failed. {process.stderr[-300:]}")
        return process.stdout.strip()

    def shell(command: str, timeout: int = 60) -> str:
        return run("shell", command, timeout=timeout)

    model = shell("getprop ro.product.model")
    if not model or shell("getprop ro.product.cpu.abi") != "arm64-v8a":
        raise RuntimeError("This installation requires an authorized ARM64 Android phone.")
    user = shell("am get-current-user")
    free = shell("df -k /data | tail -n 1").split()
    if not user.isdecimal() or len(free) < 4 or not free[3].isdecimal() or int(free[3]) < 12 * 1024 ** 2:
        raise RuntimeError("Check the Android user and provide at least 12 GiB of free space.")
    if shell("if ls -d /data/local/tmp/human-*-cpu-* >/dev/null 2>&1; then echo provisioned; fi"):
        raise RuntimeError("This phone already has a runtime. Use its provisioning record with start_phone_cpu.py.")
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    root = "/data/local/tmp/human-android-cpu-" + stamp
    linux = root + "/ubuntu"
    project = linux + "/root/human-project"
    bundle = linux + "/root/model-bundle"
    record_dir = records / stamp
    record_dir.mkdir(parents=True, exist_ok=False)
    state = record_dir / "phone-test-state.json"
    shell(f"umask 077 && mkdir {root} && mkdir {linux} {root}/runtime {root}/tmp")
    state.write_text(json.dumps({"device": serial, "model": model, "root": root,
                                 "source_commit": manifest["source_commit"]}, indent=2), encoding="utf-8")

    def transfer(name: str, dest: str) -> None:
        # No remote path or shell expression comes from the package manifest.
        target = dest + "/" + name
        run("push", str(folder / name), target, timeout=1200)
        actual = shell("sha256sum " + target, timeout=300).split()[0]
        if not re.fullmatch(r"[a-f0-9]{64}", actual) or actual != manifest["sha256"][name]:
            raise RuntimeError(f"Phone checksum mismatch for {name}")
        print("Verified", name, flush=True)

    for name, destination, option in (
        ("termux-proot-arm64.tar.gz", root + "/runtime", "-xzf"),
        ("system-arm64.tar.gz", linux, "-xzf"),
        ("venv.tar", linux + "/opt", "-xf"),
    ):
        transfer(name, root)
        shell(f"tar {option} {root}/{name} -C {destination}", timeout=1200)
    shell(f"mkdir {project} {bundle}")
    transfer("source.tar.gz", root)
    shell(f"tar -xzf {root}/source.tar.gz -C {project}", timeout=240)
    for name in ("config.json", "model.safetensors"):
        transfer(name, bundle)
    start(state, adb)
    result = run("install", "--no-incremental", "--user", user, "-r", str(folder / "HUMAN.apk"), timeout=180)
    if "Success" not in result:
        raise RuntimeError("Android did not confirm installation of H.U.M.A.N.")
    print("Installed H.U.M.A.N. Keep the local provisioning record for restarts.")
    return state


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", type=Path)
    parser.add_argument("--device", help="Authorized device ID from adb devices")
    parser.add_argument("--adb", help="Path to adb in Android platform-tools")
    parser.add_argument("--records", type=Path, default=ROOT / "outputs" / "android-phones")
    args = parser.parse_args()
    saved = provision(args.package, args.adb, args.device, args.records)
    print(saved.relative_to(ROOT) if saved.is_relative_to(ROOT) else saved.name)
