"""Validate and switch the desktop Python environment under install_human.sh's checkout lock."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from installer_environment import require, stage_environment, write_record

ROOT = Path.cwd()
CHECKS = Path(__file__).resolve().with_name("installer_environment.py")
LIVE = ROOT / ".venv"
STATE = ROOT / ".human-linux"
ORIGINAL = STATE / "original" / "venv"
PENDING = STATE / "pending"
SLOTS = ("slot-1", "slot-2", "slot-3")
LINKS = {f".human-linux/{name}/venv": name for name in ("original", *SLOTS)}
OWNER = "Human desktop environment v1\n"
VERIFIED = "Human verified private environment v1\n"


def local(path: Path) -> None:
    require(not path.is_symlink(), f"Refusing a linked installation path: {path}")


def validate_paths(env: Path) -> None:
    for part in ("", "bin", "lib", "lib/python3.12", "lib/python3.12/site-packages", "pyvenv.cfg", "bin/uv"):
        local(env / part)
    require((env / "pyvenv.cfg").is_file(), f"Missing virtual environment configuration in {env}.")
    for program in ("python", "uv", "human"):
        path = env / "bin" / program
        require(path.is_file() and os.access(path, os.X_OK), f"Missing executable: {path}")


def run(env: Path, *command: str | Path) -> None:
    variables = os.environ.copy()
    for key in ("PYTHONHOME", "PYTHONPATH", "UV_PROJECT_ENVIRONMENT", "UV_SYSTEM_PYTHON"):
        variables.pop(key, None)
    variables.update(VIRTUAL_ENV=str(env), PATH=f"{env}/bin:{variables['PATH']}", PYTHONDONTWRITEBYTECODE="1")
    subprocess.run(command, env=variables, check=True)


def verify_interpreter(env: Path) -> None:
    validate_paths(env)
    run(env, env / "bin/python", "-I", "-B", CHECKS, "verify", env)


def check(env: Path) -> None:
    validate_paths(env)
    run(env, env / "bin/python", "-I", "-B", CHECKS, "check", env, env / "bin/uv", "linux")
    print("Python packages, Game UI resources and local server checks passed.", flush=True)


def slot(name: str) -> Path:
    require(name in ("original", *SLOTS), "Invalid installer environment name.")
    folder = STATE / name
    local(folder)
    if folder.exists() and name != "original":
        marker = folder / "owner"
        local(marker)
        require(marker.is_file() and marker.read_text() == OWNER, f"Unmanaged folder at {folder}.")
    return folder


def prior(name: str) -> str:
    path = slot(name) / "prior"
    local(path)
    require(path.is_file(), "Missing rollback record. No environment was replaced.")
    old = path.read_text().strip()
    require(old in ("original", *SLOTS) and old != name, "Invalid rollback record.")
    return old


def recover() -> None:
    # The initial adoption of a real .venv uses two renames on WSL drives.
    # A subsequent writer can restore it after even an uncatchable interruption.
    if PENDING.is_symlink():
        require(os.readlink(PENDING) in LINKS, "Unrecognized pending installer link.")
        if not LIVE.is_symlink() and not LIVE.exists():
            local(slot("original") / "venv")
            require(ORIGINAL.is_dir(), "The original environment is missing.")
            ORIGINAL.rename(LIVE)
        PENDING.unlink()
    require(not PENDING.exists(), "Unexpected pending installer file.")


def prepare(active: Path, target: str) -> Path:
    # Only recycle a private scratch copy. Never use the original, active or
    # rollback environment for staging, even after a failed second upgrade.
    folder = slot(target)
    if folder.exists():
        require(folder.resolve() == STATE / target and target in SLOTS, "Unsafe staging path.")
    else:
        folder.mkdir(mode=0o700)
        (folder / "owner").write_text(OWNER)
    verified = folder / "verified"
    local(verified)
    reuse = False
    if verified.is_file():
        try:
            with verified.open("rb") as record:
                reuse = record.read(len(VERIFIED) + 1) == VERIFIED.encode()
        except OSError:
            pass
    verified.unlink(missing_ok=True)
    env = folder / "venv"
    print("Preparing an independent copy of the installed packages and optional tools.", flush=True)
    copied = stage_environment(active, env, reuse=reuse, aliases=(LIVE,))
    print(f"Staged {copied.copied:,} files ({copied.copied_bytes:,} bytes), verified and reused "
          f"{copied.reused:,} files, and skipped {copied.cache_files:,} cached bytecode files.", flush=True)
    validate_paths(env)
    run(active, active / "bin/uv", "--no-config", "venv", "--no-project", "--offline",
        "--relocatable", "--allow-existing", "--python", active / "bin/python", env)
    verify_interpreter(env)
    run(env, "bash", ROOT / "scripts/setup_venv.sh", "--staged-upgrade", env)
    return env


def publish(current: str, target: str) -> None:
    # The prior record belongs to the candidate. A failed switch therefore
    # cannot overwrite the current environment's rollback information.
    folder = slot(target)
    record = folder / "prior"
    local(record)
    write_record(record, current + "\n")
    adopting = not LIVE.is_symlink()
    if adopting:
        original = slot("original")
        original.mkdir(mode=0o700, exist_ok=True)
        require(not ORIGINAL.exists() and not ORIGINAL.is_symlink(), "Original backup already exists.")
    PENDING.symlink_to(f".human-linux/{target}/venv", target_is_directory=True)
    try:
        if adopting:
            LIVE.rename(ORIGINAL)
        PENDING.replace(LIVE)
    finally:
        recover()


def main(action: str) -> None:
    local(STATE)
    if action != "check":
        recover()
    current = "original"
    active = LIVE
    if LIVE.is_symlink():
        link = os.readlink(LIVE)
        if action == "check" and link not in LINKS:
            check(LIVE.resolve(strict=True))
            return
        require(link in LINKS, "Cannot update an externally linked .venv. Use its original checkout.")
        current = LINKS[link]
        active = slot(current) / "venv"
    if action == "check":
        check(active)
        return

    old = prior(current) if LIVE.is_symlink() else None
    if action == "rollback":
        require(old, "No previous verified environment is available.")
        target = old
        candidate = slot(target) / "venv"
    else:
        verify_interpreter(active)
        STATE.mkdir(mode=0o700, exist_ok=True)
        target = next(name for name in SLOTS if name not in (current, old))
        candidate = prepare(active, target)
    check(candidate)
    if action == "upgrade":
        write_record(slot(target) / "verified", VERIFIED)
    publish(current, target)
    print(f"{action.capitalize()} complete. Close and reopen the Game UI to use the selected environment.")


if __name__ == "__main__":
    require(sys.argv[1:] in (["upgrade"], ["rollback"], ["check"]), "Use the desktop installer.")
    try:
        main(sys.argv[1])
    except subprocess.CalledProcessError as error:
        sys.exit(error.returncode)
    except OSError as error:
        sys.exit(f"Installer could not complete the operation: {error}")
