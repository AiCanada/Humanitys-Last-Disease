"""Start the engine on one provisioned Android phone over its authorized ADB connection."""

from __future__ import annotations

import argparse
import json
import os
import re
import shlex
import shutil
import subprocess
from pathlib import Path
from time import monotonic, sleep

ROOT = Path(__file__).resolve().parent.parent
STATE = ROOT / "outputs/fold3-local/phone-test-state.json"


def find_adb(explicit: str | None, state: dict) -> str:
    if explicit:
        return explicit
    candidates = [shutil.which("adb"), state.get("adb_path")]
    for variable in ("ANDROID_SDK_ROOT", "ANDROID_HOME"):
        if os.environ.get(variable):
            candidates.append(str(Path(os.environ[variable]) / "platform-tools/adb.exe"))
    if os.environ.get("LOCALAPPDATA"):
        candidates.append(str(Path(os.environ["LOCALAPPDATA"]) / "Android/Sdk/platform-tools/adb.exe"))
    for candidate in candidates:
        if candidate and Path(candidate).is_file():
            return candidate
    raise FileNotFoundError("ADB was not found. Supply --adb with the path to platform-tools/adb.")


def provisioned_phone(state: dict) -> tuple[str, str, str]:
    """Resolve only the recorded device. Older Fold3 records lack a model field."""
    serial, root = state.get("device"), state.get("root")
    if not isinstance(serial, str) or not serial.strip() or serial.startswith("-"):
        raise ValueError("The saved phone identifier is invalid.")
    if not isinstance(root, str):
        raise ValueError("The saved phone runtime path is invalid.")
    match = re.fullmatch(r"/data/local/tmp/human-(fold3|fold6|android)-cpu-\d{8}-\d{6}", root)
    if not match:
        raise ValueError("The saved phone runtime path is invalid.")
    family = match[1]
    model = state.get("model", "SM-F926W" if family == "fold3" else None)
    prefix = {"fold3": "SM-F926", "fold6": "SM-F956", "android": ""}[family]
    if not isinstance(model, str) or not model.strip() or not model.startswith(prefix):
        raise ValueError("The saved phone model does not match the provisioned runtime.")
    return serial, root, model


def start(state_path: Path, adb_path: str | None) -> None:
    state = json.loads(state_path.read_text(encoding="utf-8-sig"))
    serial, root, model = provisioned_phone(state)
    adb = find_adb(adb_path, state)

    def shell(command: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run([adb, "-s", serial, "shell", command], capture_output=True, text=True, timeout=30)

    device = shell("getprop ro.product.model")
    if device.returncode or device.stdout.strip() != model:
        raise RuntimeError("Connect the provisioned Android phone selected by the runtime record.")
    runtime, fs = f"{root}/runtime", f"{root}/ubuntu"
    guest = (
        f"LD_LIBRARY_PATH={runtime}/lib PROOT_TMP_DIR={root}/tmp "
        f"PROOT_LOADER={runtime}/libexec/proot/loader PROOT_LOADER_32={runtime}/libexec/proot/loader32 "
        f"{runtime}/bin/proot -0 --link2symlink --sysvipc -r {fs} -b /dev -b /proc -b /sys -w /root "
        "/usr/bin/env -i HOME=/root TERM=dumb LANG=C.UTF-8 "
        "PATH=/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin "
    )
    if shell(
        f"test -x {runtime}/bin/proot && test -x {fs}/opt/human-venv/bin/python "
        f"&& test -f {fs}/root/human-project/Cell/phone_cpu_engine.py "
        f"&& test -f {fs}/root/model-bundle/model.safetensors"
    ).returncode:
        raise RuntimeError("The provisioned CPU runtime or model bundle is missing from the phone.")

    check = (
        "import json; from urllib.request import urlopen; "
        "print(json.dumps(json.load(urlopen('http://127.0.0.1:4181/api/phone-engine', timeout=3))))"
    )

    def health() -> dict | None:
        answer = shell(guest + "/opt/human-venv/bin/python -c " + shlex.quote(check))
        if answer.returncode:
            return None
        data = json.loads(answer.stdout)
        if data.get("mode") != "phone-cpu":
            raise RuntimeError("Another service is using the phone CPU engine port.")
        return data

    data = health()
    if data is None:
        launch = (
            "export PATH=/opt/human-venv/bin:$PATH; "
            "exec python -u /root/human-project/Cell/phone_cpu_engine.py "
            "--model-bundle /root/model-bundle --threads 4"
        )
        command = guest + "/bin/bash -c " + shlex.quote(launch)
        launched = shell(
            f"nohup sh -c {shlex.quote(command)} >> {root}/phone-engine.log 2>&1 "
            f"< /dev/null & echo $! > {root}/phone-engine.pid"
        )
        launched.check_returncode()
        deadline = monotonic() + 60
        while monotonic() < deadline:
            data = health()
            if data is not None:
                break
            sleep(2)
        if data is None:
            raise RuntimeError("The phone engine did not become ready. Check its phone-engine.log.")
    print(json.dumps(data, indent=2))
    print("Open H.U.M.A.N and select Use this phone (CPU generation).")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adb", help="Path to the Android platform-tools adb executable")
    parser.add_argument("--state", type=Path, default=STATE, help="Local provisioned phone runtime record")
    args = parser.parse_args()
    start(args.state, args.adb)
